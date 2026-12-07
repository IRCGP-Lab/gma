"""gma_sdb bundle: verification, SPEC format check and the tables (SPEC_gma_sdb_format_v1, v1.2 from rc3;
§87-§89, §91).

Layout (SPEC 2): MANIFEST.tsv (path, size, sha256, location git|external), MANIFEST.tsv.sha256,
BUILD_INFO.json, references.tsv, synonyms.tsv, loci/loci_definition.tsv, loci/<locus>.fasta,
loci/<locus>.alleles.tsv, matrices/<locus>.<scope>.pairwise_min_identity.tsv,
matrices/indistinguishable_pairs.tsv, groups/group_table.tsv, kraken2/gma_sdb_k2/ (Kraken2 DB),
kraken2/bracken/ (database<L>mers.kmer_distrib), genomes/<assembly>.fna.gz.
The engine reads one local folder that holds the git and the external files at their MANIFEST
paths. Accepted only when MANIFEST.tsv.sha256 holds the SHA-256 of MANIFEST.tsv (and the engine pin,
when one is given), every MANIFEST file exists with its size and SHA-256 (files above the hash limit:
size only, unless a full check is asked for) and no other file is present. A format defect raises
SdbFormatError (the engine does not repair the database; SPEC: report, do not change).
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

from ..errors import ResourceError

MANIFEST = "MANIFEST.tsv"
MANIFEST_SHA = "MANIFEST.tsv.sha256"
MANIFEST_COLS = ["path", "size", "sha256", "location"]
REFERENCE_COLS = [
    "ref_id",
    "species",
    "subspecies",
    "taxid",
    "ref_status",
    "assembly_level",
    "genome_path",
    "genome_sha256",
    "ani_use",
    "qc_flags",
]
SYNONYM_COLS = ["name", "canonical_species", "name_type", "source"]
LOCUS_COLS = [
    "locus",
    "role",
    "h37rv_gene",
    "h37rv_start",
    "h37rv_end",
    "window_name",
    "window_h37rv_start",
    "window_h37rv_end",
    "identity_threshold",
    "separation_threshold",
    "note",
]
ALLELE_COLS = [
    "allele_id",
    "ref_id",
    "species",
    "subspecies",
    "contig",
    "start",
    "end",
    "strand",
    "length",
    "completeness",
    "copy_count",
    "window_start",
    "window_end",
    "hyb_covered_ranges",
    "amp_covered_ranges",
    "include",
]
MATRIX_COLS = ["species_a", "species_b", "min_identity", "max_identity", "aligned_length", "n_allele_pairs"]
INDIST_COLS = [
    "locus",
    "scope",
    "species_a",
    "species_b",
    "max_identity",
    "threshold",
    "separation_threshold",
    "reason",
]
GROUP_COLS = [
    "group_id",
    "group_report_name",
    "member_species",
    "assay_scope",
    "evidence",
    "exception_rule",
    "version",
]
SCOPES = ("full", "window", "hyb", "amp")
ROLES = ("primary", "supporting", "wgs_only")
REF_STATUS = ("type", "non_type_reference", "mtbc_reference")
NAME_TYPES = ("canonical", "synonym", "gupta_genus_name", "species_level")  # species_level: SPEC v1.2 3-2
ASSAY_SCOPES = ("all", "wgs", "hyb", "amp")
EXCEPTION_RULES = ("", "chimaera_requires_ITS", "abscessus_subspecies_wgs_or_setting")
K2_FILES = ("hash.k2d", "opts.k2d", "taxo.k2d")
HASH_LIMIT_BYTES = 1 << 30
_RANGES = re.compile(r"(\d+-\d+)([,;]\d+-\d+)*")
_BRACKEN = re.compile(r"kraken2/bracken/database(\d+)mers\.kmer_distrib")


def species_part(taxon: str) -> str:
    """Species of a taxon label ('Mycobacterium avium subsp. avium' -> 'Mycobacterium avium')."""
    for sep in (" subsp. ", " variant "):
        if sep in taxon:
            return taxon.split(sep)[0]
    return taxon


def species_synonyms(synonyms: dict[str, str]) -> dict[str, str]:
    """Species names without a synonyms.tsv row, mapped from the rows of their subspecies / variants.

    rc1 names a species that has only subspecies references by its subspecies rows only (e.g.
    'Mycolicibacterium fortuitum subsp. fortuitum' -> 'Mycobacterium fortuitum subsp. fortuitum'), while the
    gma_sdb Kraken2 / Bracken run reports the species node ('Mycolicibacterium fortuitum'). The species part
    of the name maps to the species part of the canonical label when every such row agrees.
    """
    targets: dict[str, set[str]] = {}
    for name, canon in synonyms.items():
        sp = species_part(name)
        if sp != name and sp not in synonyms:
            targets.setdefault(sp, set()).add(species_part(canon))
    return {sp: next(iter(t)) for sp, t in sorted(targets.items()) if len(t) == 1}


class SdbFormatError(ResourceError):
    """gma_sdb differs from SPEC_gma_sdb_format_v1 (reported, not repaired). Also a synonyms.tsv name with two
    canonical names (§91, from rc3; rc1 has six such names and is no longer accepted)."""


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _table(
    path: Path, cols: list[str], problems: list[str], optional: tuple[str, ...] = ()
) -> list[dict[str, str]]:
    """Rows of a SPEC table; optional columns may be present anywhere (the others in SPEC order)."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        problems.append(f"{path.name}: cannot read ({exc})")
        return []
    rows = list(csv.reader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE))
    head = rows[0] if rows else []
    if not rows or [c for c in head if c not in optional] != cols or len(set(head)) != len(head):
        problems.append(f"{path.name}: header {head} differs from SPEC {cols} (optional {list(optional)})")
        return []
    out = []
    for i, r in enumerate(rows[1:], start=2):
        if len(r) != len(head):
            problems.append(f"{path.name}:{i}: {len(r)} fields, header {len(head)}")
            continue
        out.append(dict(zip(head, r, strict=True)))
    return out


def display_aliases(groups: list[Group]) -> dict[str, str]:
    """Result-column display (PI decision 2026-11-23): the members of a group with a limitation_note whose
    report name is one of its species are shown under that report name (e.g. M. avium / M. timonense ->
    'Mycobacterium avium'); species parts."""
    out: dict[str, str] = {}
    for g in groups:
        parts = {species_part(m) for m in g.members}
        if g.limitation_note.strip() and g.report_name in parts:
            for sp in sorted(parts - {g.report_name}):
                out[sp] = g.report_name
    return out


def parse_ranges(text: str) -> list[tuple[int, int]]:
    """'a-b;c-d' or 'a-b,c-d' (1-based, inclusive; SPEC 3-4 'range list', rc1 uses ';') -> [(a, b), ...];
    '' -> []."""
    if text == "":
        return []
    if not _RANGES.fullmatch(text):
        raise ValueError(f"malformed ranges {text!r}")
    out = []
    for part in re.split("[,;]", text):
        a, b = (int(x) for x in part.split("-"))
        if a < 1 or b < a:
            raise ValueError(f"malformed range {part!r}")
        out.append((a, b))
    return out


@dataclass(frozen=True)
class Locus:
    name: str
    role: str
    window_name: str
    identity_threshold: float | None  # None: no threshold (erm41: state only)
    separation_threshold: float | None
    note: str

    @property
    def windowed(self) -> bool:
        """A judgement window inside the locus (rpoB region V, hsp65 Telenti); '' or 'full' = whole locus."""
        return self.window_name not in ("", "full")


@dataclass(frozen=True)
class Allele:
    allele_id: str
    locus: str
    ref_id: str
    species: str
    subspecies: str
    length: int
    completeness: str
    copy_count: int
    window: tuple[int, int] | None
    hyb: tuple[tuple[int, int], ...]
    amp: tuple[tuple[int, int], ...]
    include: bool

    @property
    def taxon(self) -> str:
        """Taxon label of matrices and group members: species, or species + subspecies ('subsp. X',
        'variant X' as in rc1)."""
        return f"{self.species} {self.subspecies}" if self.subspecies else self.species

    def region(self, assay: str, use_window: bool) -> list[tuple[int, int]]:
        """Judgement window (if any) x assay covered ranges (WGS: the whole allele)."""
        base = [self.window] if use_window and self.window else [(1, self.length)]
        if assay == "Hyb":
            cov = list(self.hyb)
        elif assay == "Amp":
            cov = list(self.amp)
        else:
            cov = [(1, self.length)]
        out = []
        for s, e in base:
            for a, b in cov:
                lo, hi = max(s, a), min(e, b)
                if lo <= hi:
                    out.append((lo, hi))
        return sorted(out)


@dataclass(frozen=True)
class Group:
    group_id: str
    report_name: str
    members: frozenset[str]
    assay_scope: str
    evidence: str
    exception_rule: str
    limitation_note: str = ""  # optional column (PI decision 2026-11-23): limitation outputs only


@dataclass
class Sdb:
    path: Path
    version: str
    manifest_sha256: str
    loci: dict[str, Locus]
    alleles: dict[str, list[Allele]]
    references: list[dict[str, str]]
    synonyms: dict[str, str]
    groups: list[Group]
    indistinguishable: set[tuple[str, str, str, str]]  # (locus, scope, species_a, species_b), a < b
    bracken_lengths: tuple[int, ...]
    files: dict[str, int] = field(default_factory=dict)
    species_synonyms: dict[str, str] = field(default_factory=dict)
    display_alias: dict[str, str] = field(default_factory=dict)

    def file(self, rel: str) -> Path:
        return self.path / rel

    @property
    def kraken2_db(self) -> Path:
        return self.path / "kraken2" / "gma_sdb_k2"

    @property
    def bracken_dir(self) -> Path:
        return self.path / "kraken2" / "bracken"

    def canonical(self, name: str) -> str:
        """gma_sdb name of a taxon name (synonyms.tsv; else the species-level form of its subspecies rows)."""
        if name in self.synonyms:
            return self.synonyms[name]
        return self.species_synonyms.get(name, name)

    def groups_for(self, assay: str) -> list[Group]:
        return [g for g in self.groups if g.assay_scope in ("all", assay.lower())]

    def group_of_all(self, taxa: set[str] | frozenset[str], assay: str) -> Group | None:
        """Smallest group (fewest members, then file order) that holds every taxon (a member label, or a taxon
        of the same species as a member: rc1 members are species or subspecies labels), or None."""
        need = {species_part(t) for t in taxa}
        hits = [g for g in self.groups_for(assay) if need <= {species_part(m) for m in g.members}]
        return min(hits, key=lambda g: len(g.members)) if hits else None

    def indistinct(self, locus: str, scope: str, a: str, b: str) -> bool:
        x, y = sorted((a, b))
        return (locus, scope, x, y) in self.indistinguishable

    def record(self) -> dict[str, str]:
        return {"version": self.version, "manifest_sha256": self.manifest_sha256, "path": str(self.path)}


def load_sdb(path: Path, *, manifest_sha256: str | None = None, full_hash: bool = False) -> Sdb:
    """Verify and read a gma_sdb folder. manifest_sha256 = the engine pin of MANIFEST.tsv (None: the
    folder's own MANIFEST.tsv.sha256 only; development fixtures)."""
    label = f"gma_sdb ({path})"
    if not path.is_dir():
        raise ResourceError(f"{label}: folder not found")
    mpath, spath = path / MANIFEST, path / MANIFEST_SHA
    if not mpath.is_file() or not spath.is_file():
        raise SdbFormatError(f"{label}: {MANIFEST} or {MANIFEST_SHA} missing")
    actual = _sha(mpath)
    recorded = spath.read_text(encoding="utf-8").split()
    if not recorded or recorded[0] != actual:
        raise ResourceError(f"{label}: {MANIFEST_SHA} does not hold the SHA-256 of {MANIFEST} ({actual})")
    if manifest_sha256 is not None and actual != manifest_sha256:
        raise ResourceError(
            f"{label}: {MANIFEST} SHA-256 {actual} differs from the engine pin {manifest_sha256}"
        )
    problems: list[str] = []
    entries = _table(mpath, MANIFEST_COLS, problems)
    if problems:
        raise SdbFormatError(f"{label}: " + "; ".join(problems))
    files: dict[str, int] = {}
    bad = []
    for r in entries:
        rel = r["path"]
        pure = PurePosixPath(rel)
        if pure.is_absolute() or ".." in pure.parts or rel in (MANIFEST, MANIFEST_SHA):
            bad.append(f"{rel} (path)")
            continue
        if (
            r["location"] not in ("git", "external")
            or not r["size"].isdigit()
            or not re.fullmatch(r"[0-9a-f]{64}", r["sha256"])
        ):
            bad.append(f"{rel} (MANIFEST fields)")
            continue
        p = path / rel
        size = int(r["size"])
        if not p.is_file():
            bad.append(f"{rel} (missing)")
        elif p.stat().st_size != size:
            bad.append(f"{rel} (size)")
        elif (full_hash or size <= HASH_LIMIT_BYTES) and _sha(p) != r["sha256"]:
            bad.append(f"{rel} (SHA-256)")
        files[rel] = size
    present = {p.relative_to(path).as_posix() for p in path.rglob("*") if p.is_file() or p.is_symlink()}
    bad += [f"{x} (not in MANIFEST)" for x in sorted(present - set(files) - {MANIFEST, MANIFEST_SHA})]
    if bad:
        raise ResourceError(
            f"{label}: MANIFEST check failed: "
            + "; ".join(bad[:10])
            + (f"; and {len(bad) - 10} more" if len(bad) > 10 else "")
        )
    return _read_tables(path, files, actual, label)


def _num(text: str, what: str, problems: list[str]) -> float:
    try:
        return float(text)
    except ValueError:
        problems.append(f"{what}: not a number {text!r}")
        return float("nan")


def _read_tables(path: Path, files: dict[str, int], manifest_sha: str, label: str) -> Sdb:
    problems: list[str] = []
    for req in (
        "BUILD_INFO.json",
        "references.tsv",
        "synonyms.tsv",
        "loci/loci_definition.tsv",
        "matrices/indistinguishable_pairs.tsv",
        "groups/group_table.tsv",
        *(f"kraken2/gma_sdb_k2/{f}" for f in K2_FILES),
    ):
        if req not in files:
            problems.append(f"{req} missing")
    if problems:
        raise SdbFormatError(f"{label}: " + "; ".join(problems))
    try:
        info = json.loads((path / "BUILD_INFO.json").read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SdbFormatError(f"{label}: BUILD_INFO.json unreadable ({exc})") from exc
    version = str(info.get("version", ""))
    if not version:
        problems.append("BUILD_INFO.json: no version")
    refs = _table(path / "references.tsv", REFERENCE_COLS, problems)
    ref_ids = set()
    for r in refs:
        w = f"references.tsv {r['ref_id']}"
        if r["ref_id"] in ref_ids:
            problems.append(f"{w}: duplicate ref_id")
        ref_ids.add(r["ref_id"])
        if r["ref_status"] not in REF_STATUS:
            problems.append(f"{w}: ref_status {r['ref_status']!r}")
        if not r["taxid"].isdigit():
            problems.append(f"{w}: taxid {r['taxid']!r}")
        if not (r["ani_use"] == "yes" or r["ani_use"].startswith("no")):
            problems.append(f"{w}: ani_use {r['ani_use']!r}")
        if not r["genome_path"].startswith("genomes/") or r["genome_path"] not in files:
            problems.append(f"{w}: genome_path {r['genome_path']!r} not a MANIFEST file under genomes/")
        if not r["species"]:
            problems.append(f"{w}: empty species")
    syn_rows = _table(path / "synonyms.tsv", SYNONYM_COLS, problems)
    # SPEC v1.2 3-2: canonical_species is a references.tsv label (species + ' ' + subspecies) or the
    # species-level name of a species whose references are all subspecies labels
    ref_labels = {f"{r['species']} {r['subspecies']}" if r["subspecies"] else r["species"] for r in refs}
    sub_only = {r["species"] for r in refs} - {r["species"] for r in refs if not r["subspecies"]}
    synonyms: dict[str, str] = {}
    for r in syn_rows:
        if r["name_type"] not in NAME_TYPES:
            problems.append(f"synonyms.tsv {r['name']}: name_type {r['name_type']!r}")
        if r["canonical_species"] not in ref_labels | sub_only:
            problems.append(
                f"synonyms.tsv {r['name']}: canonical_species {r['canonical_species']!r} is neither a "
                "references.tsv label nor the species-level name of a species with subspecies references only"
            )
        prev = synonyms.setdefault(r["name"], r["canonical_species"])
        if prev != r["canonical_species"]:  # §91: one canonical name per name
            problems.append(
                f"synonyms.tsv {r['name']}: two canonical names ({prev!r}, {r['canonical_species']!r})"
            )
    loci: dict[str, Locus] = {}
    for r in _table(path / "loci" / "loci_definition.tsv", LOCUS_COLS, problems):
        w = f"loci_definition.tsv {r['locus']}"
        if r["role"] not in ROLES:
            problems.append(f"{w}: role {r['role']!r}")
        if r["window_name"] not in ("", "full") and not (r["window_h37rv_start"] and r["window_h37rv_end"]):
            problems.append(f"{w}: window {r['window_name']!r} without H37Rv coordinates")
        thr = [
            None if r[c] == "" else _num(r[c], f"{w} {c}", problems)
            for c in ("identity_threshold", "separation_threshold")
        ]
        if (thr[0] is None) != (thr[1] is None) or (thr[0] is None and r["role"] != "wgs_only"):
            problems.append(f"{w}: thresholds missing (only a wgs_only state locus may have none)")
        loci[r["locus"]] = Locus(r["locus"], r["role"], r["window_name"], thr[0], thr[1], r["note"])
    alleles: dict[str, list[Allele]] = {}
    for name, loc in loci.items():
        fa, tsv = f"loci/{name}.fasta", f"loci/{name}.alleles.tsv"
        if fa not in files or tsv not in files:
            problems.append(f"{fa} or {tsv} missing")
            continue
        rows = _table(path / tsv, ALLELE_COLS, problems)
        heads = []
        bad_seq = 0
        for line in (path / fa).read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                heads.append(line[1:])
            elif line and not re.fullmatch(r"[ACGTN]+", line):
                bad_seq += 1
        if bad_seq:
            problems.append(f"{fa}: {bad_seq} sequence lines with characters other than ACGTN")
        if any(" " in h for h in heads):
            problems.append(f"{fa}: header with a space")
        if heads != [r["allele_id"] for r in rows]:
            problems.append(f"{fa}: headers differ from {tsv} allele_id (order or set)")
        out = []
        for r in rows:
            w = f"{tsv} {r['allele_id']}"
            parts = r["allele_id"].split("|")
            if len(parts) != 3 or parts[0] != name or parts[1] != r["ref_id"] or not parts[2]:
                problems.append(f"{w}: allele_id is not '{name}|<ref_id>|<copy>'")
            if r["ref_id"] not in ref_ids:
                problems.append(f"{w}: ref_id not in references.tsv")
            if r["include"] not in ("yes", "no") or r["completeness"] not in ("full", "truncated"):
                problems.append(f"{w}: include / completeness value")
            if r["strand"] not in ("+", "-"):
                problems.append(f"{w}: strand {r['strand']!r}")
            try:
                length = int(r["length"])
                win = None
                if r["window_start"] or r["window_end"]:
                    win = (int(r["window_start"]), int(r["window_end"]))
                    if not 1 <= win[0] <= win[1] <= length:
                        raise ValueError("window outside the allele")
                elif loc.windowed and r["include"] == "yes":
                    raise ValueError("no window for an included allele of a windowed locus")
                hyb = tuple(parse_ranges(r["hyb_covered_ranges"]))
                amp = tuple(parse_ranges(r["amp_covered_ranges"]))
                if any(b > length for _, b in hyb + amp):
                    raise ValueError("covered range outside the allele")
                copies = int(r["copy_count"])
            except ValueError as exc:
                problems.append(f"{w}: {exc}")
                continue
            out.append(
                Allele(
                    r["allele_id"],
                    name,
                    r["ref_id"],
                    r["species"],
                    r["subspecies"],
                    length,
                    r["completeness"],
                    copies,
                    win,
                    hyb,
                    amp,
                    r["include"] == "yes",
                )
            )
        alleles[name] = out
    for f in files:
        m = re.fullmatch(r"matrices/([^/]+)\.([a-z]+)\.pairwise_min_identity\.tsv", f)
        if f.startswith("matrices/") and f != "matrices/indistinguishable_pairs.tsv":
            if not m or m.group(1) not in loci or m.group(2) not in SCOPES:
                problems.append(f"{f}: name is not matrices/<locus>.<scope>.pairwise_min_identity.tsv")
            else:
                _table(path / f, MATRIX_COLS, problems)
    indist = set()
    for r in _table(path / "matrices" / "indistinguishable_pairs.tsv", INDIST_COLS, problems):
        if r["locus"] not in loci or r["scope"] not in SCOPES:
            problems.append(f"indistinguishable_pairs.tsv: locus / scope {r['locus']} {r['scope']}")
        a, b = sorted((r["species_a"], r["species_b"]))
        indist.add((r["locus"], r["scope"], a, b))
    groups = []
    for r in _table(path / "groups" / "group_table.tsv", GROUP_COLS, problems, optional=("limitation_note",)):
        w = f"group_table.tsv {r['group_id']}"
        if r["assay_scope"] not in ASSAY_SCOPES:
            problems.append(f"{w}: assay_scope {r['assay_scope']!r}")
        rules = [x for x in r["exception_rule"].split(";") if x]
        if any(x not in EXCEPTION_RULES for x in rules):
            problems.append(f"{w}: exception_rule {r['exception_rule']!r}")
        members = frozenset(synonyms.get(m, m) for m in r["member_species"].split(";") if m)
        if not members:
            problems.append(f"{w}: no member_species")
        groups.append(
            Group(
                r["group_id"],
                r["group_report_name"],
                members,
                r["assay_scope"],
                r["evidence"],
                r["exception_rule"],
                r.get("limitation_note", ""),
            )
        )
    lengths = sorted(int(m.group(1)) for f in files if (m := _BRACKEN.fullmatch(f)))
    if not lengths:
        problems.append("kraken2/bracken/database<L>mers.kmer_distrib missing")
    if problems:
        raise SdbFormatError(
            f"{label}: SPEC format check failed: "
            + "; ".join(problems[:15])
            + (f"; and {len(problems) - 15} more" if len(problems) > 15 else "")
        )
    return Sdb(
        path=path,
        version=version,
        manifest_sha256=manifest_sha,
        loci=loci,
        alleles=alleles,
        references=refs,
        synonyms=synonyms,
        species_synonyms=species_synonyms(synonyms),
        display_alias=display_aliases(groups),
        groups=groups,
        indistinguishable=indist,
        bracken_lengths=tuple(lengths),
        files=files,
    )
