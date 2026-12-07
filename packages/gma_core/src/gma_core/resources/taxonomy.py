"""Kraken2 taxonomy reader and the pinned MTBC taxid lists (DECISIONS §79).

The MTBC gate counts Bracken rows whose taxonomy_id lies in the subtree of
NCBI taxid 77643 (Mycobacterium tuberculosis complex) of the Kraken2 database
that produced them. For each database the list is built once from the database
file taxo.k2d (scripts/build_mtbc_taxids.py), kept read-only under
<resources root>/taxonomy/<database>/mtbc_taxids.tsv and pinned by SHA-256 in
pins.toml. The engine accepts a list only when its hash and entry count equal
the pin.

taxo.k2d layout (Kraken2 2.x, src/taxonomy.cc Taxonomy::WriteToDisk; little
endian):
    8 bytes   magic "K2TAXDAT"
    3 x u64   node_count, name_data_len, rank_data_len
    node_count x 7 u64  parent_id, first_child, child_count, name_offset,
                        rank_offset, external_id, godparent_id
    name_data, rank_data  NUL-terminated strings addressed by the offsets
Node 0 is the reserved 'unclassified' slot and node 1 the root; parent_id and
first_child are internal node numbers, external_id is the NCBI taxid.
"""

from __future__ import annotations

import struct
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from ..errors import ResourceError

TAXO_MAGIC = b"K2TAXDAT"
_HEADER = struct.Struct("<3Q")
_NODE = struct.Struct("<7Q")
MTBC_ROOT_TAXID = 77643
TAXID_LIST_HEADER = ["taxid", "name", "rank"]


@dataclass(frozen=True)
class TaxNode:
    internal_id: int
    taxid: int
    parent_internal: int
    name: str
    rank: str


def _cstring(data: bytes, offset: int, path: Path) -> str:
    end = data.find(b"\0", offset)
    if offset >= len(data) or end < 0:
        raise ResourceError(f"{path}: string offset {offset} out of range")
    try:
        return data[offset:end].decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ResourceError(f"{path}: string at offset {offset} is not UTF-8") from exc


def read_taxo_k2d(path: Path) -> list[TaxNode]:
    """Read every node of a Kraken2 taxo.k2d file (index = internal node number)."""
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc
    if not data.startswith(TAXO_MAGIC):
        raise ResourceError(f"{path}: not a Kraken2 taxonomy file (magic)")
    pos = len(TAXO_MAGIC)
    if len(data) < pos + _HEADER.size:
        raise ResourceError(f"{path}: truncated header")
    node_count, name_len, rank_len = _HEADER.unpack_from(data, pos)
    pos += _HEADER.size
    nodes_end = pos + node_count * _NODE.size
    if len(data) != nodes_end + name_len + rank_len:
        raise ResourceError(f"{path}: size {len(data)} does not match the header")
    names = data[nodes_end:nodes_end + name_len]
    ranks = data[nodes_end + name_len:]
    out: list[TaxNode] = []
    for i in range(node_count):
        parent, _first, _count, name_off, rank_off, ext, _god = _NODE.unpack_from(
            data, pos + i * _NODE.size)
        if i == 0:
            out.append(TaxNode(0, 0, 0, "", ""))
            continue
        if parent >= node_count or (i > 1 and parent >= i):
            raise ResourceError(f"{path}: node {i} has parent {parent} (not a lower node)")
        out.append(TaxNode(i, ext, parent, _cstring(names, name_off, path),
                           _cstring(ranks, rank_off, path)))
    if node_count < 2 or out[1].taxid != 1:
        raise ResourceError(f"{path}: node 1 is not the root (taxid 1)")
    return out


def subtree(nodes: list[TaxNode], root_taxid: int) -> list[TaxNode]:
    """The node with taxid root_taxid and all its descendants, sorted by taxid."""
    roots = [n for n in nodes[1:] if n.taxid == root_taxid]
    if len(roots) != 1:
        raise ResourceError(f"taxid {root_taxid}: found {len(roots)} nodes, expected 1")
    inside = {roots[0].internal_id}
    # Parents have lower internal numbers than their children (Kraken2 invariant).
    for node in nodes[roots[0].internal_id + 1:]:
        if node.parent_internal in inside:
            inside.add(node.internal_id)
    picked = [nodes[i] for i in inside]
    taxids = [n.taxid for n in picked]
    if len(set(taxids)) != len(taxids):
        raise ResourceError(f"taxid {root_taxid}: duplicate taxids in the subtree")
    return sorted(picked, key=lambda n: n.taxid)


def format_taxid_list(nodes: Iterable[TaxNode]) -> str:
    lines = ["\t".join(TAXID_LIST_HEADER)]
    for n in nodes:
        for text in (n.name, n.rank):
            if "\t" in text or "\n" in text:
                raise ResourceError(f"taxid {n.taxid}: name or rank contains a tab or newline")
        lines.append(f"{n.taxid}\t{n.name}\t{n.rank}")
    return "\n".join(lines) + "\n"


@dataclass(frozen=True)
class TaxidList:
    """A verified MTBC taxid list (taxids as decimal text, as in Bracken output)."""

    database: str
    path: Path
    sha256: str
    taxids: frozenset[str]
    names: dict[str, str]

    def record(self) -> dict[str, str]:
        return {"database": self.database, "sha256": self.sha256,
                "entries": str(len(self.taxids))}


def parse_taxid_list(path: Path, root_taxid: int) -> tuple[frozenset[str], dict[str, str]]:
    try:
        lines = path.read_text(encoding="utf-8").split("\n")
    except (OSError, UnicodeDecodeError) as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc
    if lines and lines[-1] == "":
        lines.pop()
    if not lines or lines[0].split("\t") != TAXID_LIST_HEADER:
        raise ResourceError(f"{path}: unexpected header")
    names: dict[str, str] = {}
    for lineno, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != 3 or not cells[0].isdigit() or not cells[1]:
            raise ResourceError(f"{path}:{lineno}: malformed line")
        if cells[0] in names:
            raise ResourceError(f"{path}:{lineno}: duplicate taxid {cells[0]}")
        names[cells[0]] = cells[1]
    if str(root_taxid) not in names:
        raise ResourceError(f"{path}: root taxid {root_taxid} not listed")
    return frozenset(names), names
