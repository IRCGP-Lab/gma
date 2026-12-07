"""Kraken2 taxo.k2d reader, MTBC subtree and pinned taxid lists (DECISIONS §79)."""

from __future__ import annotations

import shutil
import struct
from pathlib import Path

import pytest

from gma_core.errors import ResourceError
from gma_core.resources import (
    load_pins,
    taxid_list_for,
    verify_all_taxid_lists,
    verify_reference,
    verify_taxid_list,
)
from gma_core.resources.taxonomy import (
    TAXO_MAGIC,
    format_taxid_list,
    parse_taxid_list,
    read_taxo_k2d,
    subtree,
)

# internal id: (parent internal id, taxid, name, rank); parents precede children
NODES = [
    (0, 0, "", ""),
    (0, 1, "root", "no rank"),
    (1, 1763, "Mycobacterium", "genus"),
    (2, 77643, "Mycobacterium tuberculosis complex", "species group"),
    (2, 1764, "Mycobacterium avium", "species"),
    (3, 1773, "Mycobacterium tuberculosis", "species"),
    (3, 78331, "Mycobacterium canetti", "species"),
    (5, 1765, "Mycobacterium tuberculosis variant bovis", "biotype"),
    (4, 1767, "Mycobacterium intracellulare", "species"),
]


def write_taxo(path: Path, nodes=NODES) -> Path:
    names = b""
    ranks = b""
    packed = b""
    for parent, taxid, name, rank in nodes:
        name_off, rank_off = len(names), len(ranks)
        names += name.encode() + b"\0"
        ranks += rank.encode() + b"\0"
        packed += struct.pack("<7Q", parent, 0, 0, name_off, rank_off, taxid, 0)
    path.write_bytes(TAXO_MAGIC + struct.pack("<3Q", len(nodes), len(names), len(ranks)) + packed
                     + names + ranks)
    return path


def test_reader_and_subtree(tmp_path: Path) -> None:
    nodes = read_taxo_k2d(write_taxo(tmp_path / "taxo.k2d"))
    assert [n.taxid for n in nodes] == [0, 1, 1763, 77643, 1764, 1773, 78331, 1765, 1767]
    picked = subtree(nodes, 77643)
    assert [(n.taxid, n.rank) for n in picked] == [
        (1765, "biotype"), (1773, "species"), (77643, "species group"), (78331, "species")]
    text = format_taxid_list(picked)
    assert text.splitlines()[0] == "taxid\tname\trank"
    out = tmp_path / "mtbc_taxids.tsv"
    out.write_text(text)
    taxids, names = parse_taxid_list(out, 77643)
    assert taxids == frozenset({"1765", "1773", "77643", "78331"})
    assert names["78331"] == "Mycobacterium canetti"


def test_reader_rejects_defects(tmp_path: Path) -> None:
    bad = tmp_path / "bad.k2d"
    bad.write_bytes(b"NOTMAGIC" + b"\0" * 40)
    with pytest.raises(ResourceError, match="magic"):
        read_taxo_k2d(bad)
    good = write_taxo(tmp_path / "taxo.k2d").read_bytes()
    (tmp_path / "trunc.k2d").write_bytes(good[:-3])
    with pytest.raises(ResourceError, match="does not match the header"):
        read_taxo_k2d(tmp_path / "trunc.k2d")
    nodes = read_taxo_k2d(tmp_path / "taxo.k2d")
    with pytest.raises(ResourceError, match="found 0 nodes"):
        subtree(nodes, 999)


def test_list_parser_rejects_defects(tmp_path: Path) -> None:
    p = tmp_path / "l.tsv"
    for text, msg in (("taxid\tname\n", "header"), ("taxid\tname\trank\nx\ty\tz\n", "malformed"),
                      ("taxid\tname\trank\n1773\tM\tspecies\n", "root taxid 77643"),
                      ("taxid\tname\trank\n77643\tC\tg\n77643\tC\tg\n", "duplicate")):
        p.write_text(text)
        with pytest.raises(ResourceError, match=msg):
            parse_taxid_list(p, 77643)


def test_pins_list_both_databases() -> None:
    pins = load_pins()
    assert set(pins.taxonomy) == {"K2_DB_standard_251015", "species_v1"}
    assert pins.taxonomy["K2_DB_standard_251015"].entries == 171
    assert pins.taxonomy["species_v1"].entries == 2
    assert all(p.root_taxid == 77643 for p in pins.taxonomy.values())
    ref = pins.references["NC_000962.3"]
    assert ref.length == 4411532 and ref.sha256.startswith("5cbe4bc8")


@pytest.mark.resources
def test_reference_verifies_and_tampered_copy_fails(resources_dir: Path, tmp_path: Path) -> None:
    pin = load_pins().references["NC_000962.3"]
    assert verify_reference(resources_dir, pin).fasta.is_file()
    for rel in (pin.file, pin.fai_file):
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(resources_dir / rel, tmp_path / rel)
    (tmp_path / pin.fai_file).write_text("NC_000962.3\t1\t13\t70\t71\n")
    with pytest.raises(ResourceError, match="differs from the engine pin"):
        verify_reference(tmp_path, pin)


@pytest.mark.resources
def test_real_lists_verify_and_tampered_copy_fails(resources_dir: Path, tmp_path: Path) -> None:
    pins = load_pins()
    lists = verify_all_taxid_lists(resources_dir, pins)
    wgs = lists["K2_DB_standard_251015"]
    # S-level taxa that the v1 labels did not count are in the list (DECISIONS §79)
    assert {"78331", "2583589", "2583631", "1773", "1305738"} <= wgs.taxids
    assert lists["species_v1"].taxids == frozenset({"1773", "77643"})
    with pytest.raises(ResourceError, match="no pinned MTBC taxid list"):
        taxid_list_for(resources_dir, "other_db", 77643, pins)
    with pytest.raises(ResourceError, match="root taxid"):
        taxid_list_for(resources_dir, "species_v1", 1773, pins)
    pin = pins.taxonomy["species_v1"]
    copy = tmp_path / pin.file
    copy.parent.mkdir(parents=True)
    shutil.copyfile(resources_dir / pin.file, copy)
    copy.write_text(copy.read_text() + "1765\tx\tbiotype\n")
    with pytest.raises(ResourceError, match="differs from the engine pin"):
        verify_taxid_list(tmp_path, pin)
