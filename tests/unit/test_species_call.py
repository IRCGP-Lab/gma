"""Species module without external tools (TASK step 10, 3-7): gma_sdb SPEC format check, locus judgement
rules, categories A-E, exception rules, WGS final call with ANI, mixture display, consensus parsing."""

from __future__ import annotations

import hashlib
import shutil
from collections import Counter
from pathlib import Path

import pytest

from gma_core.errors import ConfigError, ResourceError
from gma_core.species import call as sc
from gma_core.species import loci as sl
from gma_core.species.sdb import SdbFormatError, load_sdb

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "species_sdb_v1"
AV, IN, CH, KA, PE = (
    "Mycobacterium avium",
    "Mycobacterium intracellulare",
    "Mycobacterium intracellulare subsp. chimaera",
    "Mycobacterium kansasii",
    "Mycobacterium persicum",
)
AB, FO = "Mycobacterium abscessus", "Mycobacterium fortuitum"
PARAMS = {
    "species.genus_locus": "rrs",
    "species.genus_min_identity": 99.0,
    "species.novel_max_identity": 97.0,
    "species.ani_species_min": 96.0,
    "species.ani_hold_min": 95.0,
    "species.mixture_min_fraction": 0.03,
    "species.mixture_min_reads": 20,
    "species.mixture_min_loci": 2,
    "species.wgs_mixture_ignore_below": 0.002,
    "species.wgs_mixture_report_from": 0.05,
}


def _manifest(root: Path) -> None:
    rows = []
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if p.is_file() and rel not in ("MANIFEST.tsv", "MANIFEST.tsv.sha256"):
            loc = "external" if rel.startswith(("kraken2/", "genomes/")) else "git"
            rows.append(f"{rel}\t{p.stat().st_size}\t{hashlib.sha256(p.read_bytes()).hexdigest()}\t{loc}\n")
    (root / "MANIFEST.tsv").write_text("path\tsize\tsha256\tlocation\n" + "".join(rows))
    sha = hashlib.sha256((root / "MANIFEST.tsv").read_bytes()).hexdigest()
    (root / "MANIFEST.tsv.sha256").write_text(f"{sha}  MANIFEST.tsv\n")


@pytest.fixture
def sdb_copy(tmp_path: Path) -> Path:
    """The fixture tables with placeholder Kraken2 files (format checks do not read the database)."""
    root = tmp_path / "sdb"
    shutil.copytree(FIXTURE, root)
    k2 = root / "kraken2" / "gma_sdb_k2"
    k2.mkdir(parents=True)
    for f in ("hash.k2d", "opts.k2d", "taxo.k2d"):
        (k2 / f).write_bytes(b"placeholder")
    (root / "kraken2" / "bracken").mkdir()
    (root / "kraken2" / "bracken" / "database150mers.kmer_distrib").write_text("placeholder\n")
    _manifest(root)
    return root


def test_fixture_reads_in_spec_format(sdb_copy: Path) -> None:
    sdb = load_sdb(sdb_copy)
    assert sdb.version == "2.0.0-fixture1" and sdb.bracken_lengths == (150,)
    assert set(sdb.loci) == {"rpoB", "hsp65", "ITS", "rrs", "gyrB", "erm41"}
    assert sdb.loci["rpoB"].identity_threshold == 98 and sdb.loci["hsp65"].identity_threshold == 97
    assert all(a.window for a in sdb.alleles["rpoB"] if a.include)
    assert sdb.group_of_all({AV, CH}, "Hyb").group_id == "MAC"
    assert sdb.group_of_all({AV, KA}, "Hyb") is None
    assert sdb.indistinct("rpoB", "window", IN, CH)
    with pytest.raises(ResourceError, match="engine pin"):
        load_sdb(sdb_copy, manifest_sha256="0" * 64)


def test_species_name_from_subspecies_synonyms(sdb_copy: Path) -> None:
    """rc1: a species with only subspecies references has subspecies rows only; the Bracken species node
    ('Mycolicibacterium fortuitum') takes their species (not a second species of a fortuitum call)."""
    p = sdb_copy / "synonyms.tsv"
    rows = [
        r
        for r in p.read_text().splitlines(keepends=True)
        if not r.startswith("Mycolicibacterium fortuitum\t")
    ]
    for name, canon in (
        ("Mycolicibacterium fortuitum subsp. fortuitum", f"{FO} subsp. fortuitum"),
        ("Mycobacterium fortuitum subsp. fortuitum", f"{FO} subsp. fortuitum"),  # labels only (SPEC v1.2 3-2)
        ("Mycobacterium testii variant x", PE),  # rows that disagree: no species-level name
        ("Mycobacterium testii variant y", KA),
    ):
        rows.append(f"{name}\t{canon}\tsynonym\tx\n")
    p.write_text("".join(rows))
    _manifest(sdb_copy)
    sdb = load_sdb(sdb_copy)
    assert sdb.canonical("Mycolicibacterium fortuitum") == FO
    assert sdb.canonical("Mycobacteroides abscessus") == AB  # own row
    assert sdb.canonical("Mycobacterium testii") == "Mycobacterium testii"
    br = [(sdb.canonical("Mycolicibacterium fortuitum"), 0.97), (AB, 0.03)]
    mix, second = sc.wgs_mixture(br, {f"{FO} subsp. fortuitum"}, PARAMS)
    assert [m["species"] for m in mix] == [AB] and second.startswith(f"{AB} (low-level,")


def test_synonyms_one_canonical_name(sdb_copy: Path) -> None:
    """§91: a name with two canonical names stops the engine (rc1 had six); a repeated row with the same
    canonical name is accepted."""
    syn = sdb_copy / "synonyms.tsv"
    base = syn.read_text()
    syn.write_text(base + "Mycobacteroides abscessus\tMycobacterium abscessus\tgupta_genus_name\trepeat\n")
    _manifest(sdb_copy)
    assert load_sdb(sdb_copy).canonical("Mycobacteroides abscessus") == AB
    syn.write_text(
        base + "Mycobacterium tuberculosis\tMycobacterium tuberculosis variant bovis\tsynonym\tx\n"
    )
    _manifest(sdb_copy)
    with pytest.raises(SdbFormatError, match="Mycobacterium tuberculosis: two canonical names"):
        load_sdb(sdb_copy)


def test_synonyms_spec_v1_2(sdb_copy: Path) -> None:
    """SPEC v1.2 3-2 (rc3): name_type species_level; canonical_species is a references.tsv label or the
    species-level name of a species with subspecies references only."""
    syn = sdb_copy / "synonyms.tsv"
    row = f"{FO}\t{FO}\t"
    base = syn.read_text().replace(row + "canonical", row + "species_level")
    syn.write_text(base)
    _manifest(sdb_copy)
    assert load_sdb(sdb_copy).canonical("Mycolicibacterium fortuitum") == "Mycobacterium fortuitum"
    for target in ("Mycobacterium novum", "Mycobacterium kansasii subsp. x"):
        syn.write_text(base + f"Mycobacterium example\t{target}\tsynonym\tx\n")
        _manifest(sdb_copy)
        with pytest.raises(SdbFormatError, match="canonical_species .* is neither a references.tsv label"):
            load_sdb(sdb_copy)
    syn.write_text(base.replace("\tspecies_level\t", "\tspecies_lvl\t"))
    _manifest(sdb_copy)
    with pytest.raises(SdbFormatError, match="name_type 'species_lvl'"):
        load_sdb(sdb_copy)


def test_pair_rows_are_ordinary_groups(sdb_copy: Path) -> None:
    """§91: a pair row of group_table.tsv (indistinguishable species, e.g. M. avium/M. timonense in rc3) is
    handled like any group: the smallest group holding the taxa, its group_report_name; the widest group for
    the ANI entry."""
    gt = sdb_copy / "groups" / "group_table.tsv"
    gt.write_text(
        gt.read_text()
        + "MAV_IN\tMycobacterium avium/Mycobacterium intracellulare\tMycobacterium avium subsp. avium;"
        "Mycobacterium intracellulare\tall\tani_ge96\t\tv1\n"
    )
    _manifest(sdb_copy)
    sdb = load_sdb(sdb_copy)
    assert sdb.group_of_all({AV, IN}, "WGS").group_id == "MAV_IN"
    assert sc.widest_group(sdb, AV, "WGS").group_id == "MAC"
    m = {**PARAMS, "species.ani_species_margin_pp": "0.5"}
    loc = sc.SpeciesCallResult(call="Mycobacterium avium complex", category="B", group="MAC")
    out = sc.wgs_final(sdb, loc, _ani((AV, 99.0), (IN, 98.8)), m)
    assert (out.call, out.category, out.group) == (
        "Mycobacterium avium/Mycobacterium intracellulare",
        "B",
        "MAV_IN",
    )
    one = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "species", (AV,), [(AV, 100)]),
            _r("hsp65", "primary", "not_assessable", (), []),
        ],
        PARAMS,
    )
    assert (one.category, one.group) == (
        "B",
        "MAV_IN",
    )  # single locus: the smallest group holding the species


def test_limitation_note_groups(sdb_copy: Path) -> None:
    """PI decision 2026-11-23: the taxa of a group with a limitation_note (column optional) are shown under
    the group report name in the result columns; the note goes to the limitation outputs only."""
    gt = sdb_copy / "groups" / "group_table.tsv"
    rows = gt.read_text().splitlines()
    rows = [rows[0] + "\tlimitation_note"] + [r + "\t" for r in rows[1:]]
    rows.append(
        "PAIR_X\tMycobacterium avium\tMycobacterium avium subsp. avium;Mycobacterium intracellulare\tall\t"
        "ani_ge96\t\tv1\tTest limitation: M. intracellulare is not separated from M. avium."
    )
    gt.write_text("\n".join(rows) + "\n")
    _manifest(sdb_copy)
    sdb = load_sdb(sdb_copy)
    assert sdb.display_alias == {IN: "Mycobacterium avium"}
    assert next(g for g in sdb.groups if g.group_id == "MAC").limitation_note == ""
    text = "rpoB:ambiguous Mycobacterium avium/Mycobacterium intracellulare 100.00% (aln 1.00, gap 0.00)"
    assert (
        sc.display_text(text, sdb.display_alias)
        == "rpoB:ambiguous Mycobacterium avium 100.00% (aln 1.00, gap 0.00)"
    )
    out = sc.SpeciesCallResult(
        call=IN, category="A", group="PAIR_X", ani=f"{IN} 99.10% (R1)", notes=[f"ANI {IN}"]
    )
    sc.apply_display(out, sdb.display_alias)
    assert (out.call, out.ani, out.notes) == (
        "Mycobacterium avium",
        "Mycobacterium avium 99.10% (R1)",
        ["ANI Mycobacterium avium"],
    )
    assert sc.limitation_rows(sdb, out) == [
        {
            "Topic": "Species_group PAIR_X",
            "Limitation": "Test limitation: M. intracellulare is not separated from M. avium.",
        }
    ]
    assert sc.limitation_rows(sdb, sc.SpeciesCallResult(call=AV, category="B", group="MAC")) == []
    res = [_r("rpoB", "primary", "species", (AV,), [(AV, 100)], {AV: 900, IN: 100})]
    assert (
        sc.panel_mixture(res, {AV}, PARAMS, frozenset(), sdb.display_alias)[0] == []
    )  # merged into the call
    gt.write_text("\n".join(rows[:-1] + [rows[-1] + "\textra"]) + "\n")
    _manifest(sdb_copy)
    with pytest.raises(SdbFormatError, match="group_table.tsv"):
        load_sdb(sdb_copy)


@pytest.mark.parametrize("defect", ["header", "allele_id", "extra_file", "fasta_header", "group_scope"])
def test_format_defects_are_reported_not_repaired(sdb_copy: Path, defect: str) -> None:
    if defect == "header":
        p = sdb_copy / "references.tsv"
        p.write_text(p.read_text().replace("ani_use", "ani_used", 1))
    elif defect == "allele_id":
        p = sdb_copy / "loci" / "gyrB.alleles.tsv"
        p.write_text(p.read_text().replace("gyrB|GCF_009741445.1|1", "gyrB-GCF_009741445.1-1"))
    elif defect == "fasta_header":
        p = sdb_copy / "loci" / "gyrB.fasta"
        p.write_text(p.read_text().replace(">gyrB|GCF_009741445.1|1", ">gyrB|GCF_009741445.1|1 extra"))
    elif defect == "group_scope":
        p = sdb_copy / "groups" / "group_table.tsv"
        p.write_text(p.read_text().replace("\tall\t", "\tpanel\t", 1))
    if defect == "extra_file":
        (sdb_copy / "loci" / "notes.txt").write_text("x\n")
        with pytest.raises(ResourceError, match="not in MANIFEST"):
            load_sdb(sdb_copy)
        return
    _manifest(sdb_copy)
    with pytest.raises(SdbFormatError):
        load_sdb(sdb_copy)


def _r(
    locus: str,
    role: str,
    result: str,
    taxa: tuple[str, ...],
    idents: list[tuple[str, float]],
    counts: dict[str, int] | None = None,
    pairs: int = 100,
) -> sl.LocusResult:
    ids = [sl.SpeciesIdentity(sp, f"{locus}|x{i}|1", ident, 1.0) for i, (sp, ident) in enumerate(idents)]
    return sl.LocusResult(
        locus,
        role,
        pairs,
        Counter(counts or {}),
        idents[0][0] if idents else None,
        "a",
        700,
        700,
        ids,
        result,
        taxa,
        "-",
        allele_identities=ids,
    )


@pytest.fixture
def sdb(sdb_copy: Path):
    return load_sdb(sdb_copy)


def test_judge_locus_threshold_separation_and_indistinguishable(sdb) -> None:
    ids = [sl.SpeciesIdentity(AV, "a", 99.5, 1.0), sl.SpeciesIdentity(IN, "b", 94.0, 1.0)]
    assert sl.judge_locus(sdb, "WGS", "rpoB", ids)[:2] == ("species", (AV,))
    ids = [sl.SpeciesIdentity(AV, "a", 97.5, 1.0), sl.SpeciesIdentity(IN, "b", 94.0, 1.0)]
    assert sl.judge_locus(sdb, "WGS", "rpoB", ids)[0] == "below_threshold"  # rpoB >= 98 (loci_definition)
    assert sl.judge_locus(sdb, "WGS", "hsp65", ids)[0] == "species"  # hsp65 >= 97
    ids = [sl.SpeciesIdentity(CH, "a", 100.0, 1.0), sl.SpeciesIdentity(IN, "b", 99.6, 1.0)]
    assert sl.judge_locus(sdb, "Hyb", "rpoB", ids)[:2] == ("species", (IN,))  # taxa of one species
    ids = [sl.SpeciesIdentity(AV, "a", 100.0, 1.0), sl.SpeciesIdentity(IN, "b", 99.6, 1.0)]
    assert sl.judge_locus(sdb, "Hyb", "rpoB", ids)[:2] == ("group", ("MAC",))
    ids = [sl.SpeciesIdentity(CH, "a", 100.0, 1.0), sl.SpeciesIdentity(IN, "b", 90.0, 1.0)]
    res, taxa, why = sl.judge_locus(sdb, "Hyb", "rpoB", ids)  # indistinguishable pair of the fixture matrix
    assert (res, taxa) == ("species", (IN,)) and "taxa of one species" in why
    ids = [sl.SpeciesIdentity(AV, "a", 99.9, 1.0), sl.SpeciesIdentity(KA, "b", 99.5, 1.0)]
    assert sl.judge_locus(sdb, "WGS", "gyrB", ids)[0] == "ambiguous"


def test_categories(sdb) -> None:
    a = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "species", (AV,), [(AV, 100)]),
            _r("hsp65", "primary", "species", (AV,), [(AV, 100)]),
            _r("ITS", "primary", "below_threshold", (AV,), [(AV, 98)]),
        ],
        PARAMS,
    )
    assert (a.call, a.category, a.group) == (AV, "A", "MAC")
    b = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "species", (AV,), [(AV, 100)]),
            _r("hsp65", "primary", "species", (IN,), [(IN, 100)]),
        ],
        PARAMS,
    )
    assert (b.call, b.category, b.group) == ("Mycobacterium avium complex", "B", "MAC")
    one = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "species", (KA,), [(KA, 100)]),
            _r("hsp65", "primary", "not_assessable", (), []),
        ],
        PARAMS,
    )
    assert (one.call, one.category, one.group) == ("Mycobacterium kansasii complex", "B", "MKC")
    assert one.notes == ["Species candidate Mycobacterium kansasii supported by one primary locus (rpoB)",
                         sc.HYB_GROUP_WGS_NOTE]  # v2.1 V21-08: Hyb group-level call
    assert b.notes == [sc.HYB_GROUP_WGS_NOTE] and a.notes == []
    for assay in ("WGS", "Amp"):  # V21-08 is a Hyb note (Amp has its own NTM note)
        bw = sc.locus_category(sdb, assay, [_r("rpoB", "primary", "species", (AV,), [(AV, 100)]),
                                            _r("hsp65", "primary", "species", (IN,), [(IN, 100)])], PARAMS)
        assert bw.category == "B" and sc.HYB_GROUP_WGS_NOTE not in bw.notes
    xen = "Mycobacterium xenopi"
    nog = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("hsp65", "primary", "species", (xen,), [(xen, 99.0)]),
            _r("rpoB", "primary", "not_assessable", (), []),
        ],
        PARAMS,
    )
    assert (nog.call, nog.category, nog.group) == ("Mycobacterium sp.", "C", "-")  # in no group: genus level
    assert nog.notes == [f"Species candidate {xen} supported by one primary locus (hsp65)"]
    d = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "species", (AV,), [(AV, 100)]),
            _r("hsp65", "primary", "species", (FO,), [(FO, 100)]),
        ],
        PARAMS,
    )
    assert (d.call, d.category) == ("Not determined", "D")
    c = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "below_threshold", (AV,), [(AV, 97.5)]),
            _r("rrs", "supporting", "below_threshold", (AV,), [(AV, 99.4)]),
        ],
        PARAMS,
    )
    assert (c.call, c.category) == ("Mycobacterium sp.", "C")
    novel = sc.locus_category(
        sdb,
        "Hyb",
        [
            _r("rpoB", "primary", "below_threshold", (AV,), [(AV, 92.0)]),
            _r("rrs", "supporting", "below_threshold", (AV,), [(AV, 96.5)]),
        ],
        PARAMS,
    )
    assert (novel.category, novel.call) == ("D", "Not determined") and "novel" in novel.notes[0]
    none = sc.locus_category(sdb, "Hyb", [_r("rpoB", "primary", "not_assessable", (), [])], PARAMS)
    assert (none.category, none.notes) == ("-", ["No locus assessable"])


@pytest.mark.parametrize("rule", ["none", "L2R", "L2b"])
def test_locus_intersection_rules(sdb, rule: str) -> None:
    """§91: the allowed species (identity threshold and separation per locus) intersect in one species."""
    p = {**PARAMS, "species.locus_intersection_rule": rule}
    its_only = [  # ITS alone gives the species (100% to one species only): never A
        _r("ITS", "primary", "species", (PE,), [(PE, 100.0), (KA, 98.5)]),
        _r("rpoB", "primary", "ambiguous", (KA, PE), [(KA, 99.6), (PE, 99.4)]),
        _r("hsp65", "primary", "group", ("MKC",), [(KA, 99.2), (PE, 99.0)]),
    ]
    assert sl.allowed_species(sdb, "Hyb", its_only[0]) == {PE}
    out = sc.locus_category(sdb, "Hyb", its_only, p)
    assert (out.call, out.category, out.group) == ("Mycobacterium kansasii complex", "B", "MKC")
    rpob = [  # rpoB at species level, the other primary loci allow the species: A with L2R only
        _r("rpoB", "primary", "species", (KA,), [(KA, 99.8), (PE, 98.2)]),
        _r("hsp65", "primary", "group", ("MKC",), [(KA, 99.2), (PE, 99.0)]),
        _r("ITS", "primary", "ambiguous", (KA, PE), [(KA, 100.0), (PE, 99.5)]),
    ]
    out = sc.locus_category(sdb, "Hyb", rpob, p)
    if rule == "L2R":
        assert (out.call, out.category, out.group) == (KA, "A", "MKC")
        assert out.notes == ["Locus intersection rule L2R: Mycobacterium kansasii"]
    else:
        assert (out.call, out.category) == ("Mycobacterium kansasii complex", "B")
    two = [rpob[0], _r("hsp65", "primary", "species", (KA,), [(KA, 99.5), (PE, 98.0)]), rpob[2]]
    assert sc.locus_category(sdb, "Hyb", two, p).category == "A"  # two loci at species level: A in every rule
    against = [rpob[0], _r("hsp65", "primary", "species", (PE,), [(PE, 99.5), (KA, 98.0)]), rpob[2]]
    assert sc.locus_category(sdb, "Hyb", against, p).category == "B"  # a primary locus supports another
    alone = [rpob[0], _r("hsp65", "primary", "not_assessable", (), [])]
    assert "one primary locus" in sc.locus_category(sdb, "Hyb", alone, p).notes[0]  # one supporting locus


def test_chimaera_requires_its(sdb) -> None:
    res = [
        _r("rpoB", "primary", "species", (CH,), [(CH, 100)]),
        _r("hsp65", "primary", "species", (CH,), [(CH, 100)]),
        _r("ITS", "primary", "species", (IN,), [(IN, 100)]),
    ]
    out = sc.locus_category(sdb, "Hyb", res, PARAMS)  # ITS against: group (B), not A
    assert (out.call, out.category) == ("Mycobacterium avium complex", "B")
    res[2] = _r("ITS", "primary", "not_assessable", (), [])
    out = sc.locus_category(sdb, "Hyb", res, PARAMS)
    assert (out.call, out.category) == ("Mycobacterium avium complex", "B")
    assert any(n.startswith("chimaera_requires_ITS") for n in out.notes)
    res[2] = _r("ITS", "primary", "species", (CH,), [(CH, 100)])
    out = sc.locus_category(sdb, "Hyb", res, PARAMS)
    assert (out.call, out.category) == (CH, "A")


@pytest.mark.parametrize("show", [False, True])
def test_abscessus_subspecies_setting(sdb, show: bool) -> None:
    out = sc.SpeciesCallResult(call=AB, category="A", group="MABC")
    votes = {
        "rpoB": ["subsp. massiliense"],
        "rrs": ["subsp. abscessus", "subsp. bolletii", "subsp. massiliense"],
    }
    sc.abscessus_subspecies(sdb, "Hyb", out, votes, show, None, 98.0)
    assert out.subspecies_candidate == "subsp. massiliense"
    assert out.call == (f"{AB} subsp. massiliense" if show else AB)
    wgs = sc.SpeciesCallResult(call=AB, category="A", group="MABC")
    ani = [{"ref_id": "r", "species": AB, "subspecies": "subsp. bolletii", "ani": "97.50"}]
    sc.abscessus_subspecies(sdb, "WGS", wgs, votes, False, ani, 98.0)
    assert wgs.subspecies_candidate.startswith("not determined (ANI") and wgs.call == AB


def _ani(*rows: tuple[str, float]) -> list[dict[str, str]]:
    """ANI rows; a label 'species subsp. X' is split into species and subspecies (references.tsv)."""
    out = []
    for i, (label, a) in enumerate(rows):
        sp, _, sub = label.partition(" subsp. ")
        out.append(
            {
                "ref_id": f"R{i}",
                "species": sp,
                "subspecies": f"subsp. {sub}" if sub else "",
                "ani": f"{a:.2f}",
            }
        )
    return out


def test_wgs_final_with_ani(sdb) -> None:
    def loc(call: str, cat: str, group: str = "-") -> sc.SpeciesCallResult:
        return sc.SpeciesCallResult(call=call, category=cat, group=group)

    assert sc.wgs_final(sdb, loc(AV, "A", "MAC"), _ani((AV, 99.1), (IN, 88.0)), PARAMS).category == "A"
    c = sc.wgs_final(sdb, loc("Mycobacterium sp.", "C"), _ani((KA, 98.0)), PARAMS)
    assert (c.call, c.category, c.group) == (KA, "A", "MKC")  # ANI decides when loci give no species
    g = sc.wgs_final(sdb, loc(CH, "A", "MAC"), _ani((CH, 99.0), (IN, 96.5)), PARAMS)
    assert (g.call, g.category) == (CH, "A")  # ANI at species level; the locus subspecies label is kept
    g = sc.wgs_final(sdb, loc(AV, "A", "MAC"), _ani((AV, 99.0), (IN, 96.5)), PARAMS)
    assert (g.call, g.category, g.group) == ("Mycobacterium avium complex", "B", "MAC")  # two species > 96%
    h = sc.wgs_final(sdb, loc(AV, "A", "MAC"), _ani((AV, 95.5)), PARAMS)
    assert (h.call, h.category) == (AV, "A") and "hold band" in h.notes[0]
    n = sc.wgs_final(sdb, loc("Mycobacterium sp.", "C"), _ani((AV, 90.0)), PARAMS)
    assert n.category == "D" and "novel" in n.notes[0]
    x = sc.wgs_final(sdb, loc(AV, "A", "MAC"), _ani((KA, 99.0)), PARAMS)
    assert (x.call, x.category) == ("Not determined", "D") and "disagree" in x.notes[0]
    y = sc.wgs_final(sdb, loc(IN, "A", "MAC"), _ani((AV, 99.0)), PARAMS)
    assert (y.call, y.category) == ("Mycobacterium avium complex", "B")


def test_ani_entry_by_species_or_group(sdb) -> None:
    """§91 A1: the top species, or the widest group of the top species, holds >= 0.90; a species outside that
    group at >= 5% is a mixture (no ANI)."""
    ok, why = sc.ani_entry(sdb, [(AV, 0.93), (IN, 0.07)], 0.90, 0.05)
    assert ok and why.startswith("top species")
    ok, why = sc.ani_entry(sdb, [(AV, 0.60), (IN, 0.35), (KA, 0.03)], 0.90, 0.05)
    assert ok and why.startswith("group MAC 0.9500")
    ok, why = sc.ani_entry(sdb, [(AV, 0.60), (IN, 0.25), (KA, 0.15)], 0.90, 0.05)
    assert not ok and why.startswith("no dominant species or group")
    ok, why = sc.ani_entry(sdb, [(AV, 0.86), (IN, 0.06), (KA, 0.08)], 0.90, 0.05)
    assert not ok and why.startswith("mixture: Mycobacterium kansasii")
    ok, why = sc.ani_entry(sdb, [("Mycobacterium xenopi", 0.94), (AV, 0.06)], 0.90, 0.05)
    assert not ok and why.startswith("mixture: Mycobacterium avium")  # no group: outside = other species
    assert sc.ani_entry(sdb, [("Mycobacterium xenopi", 0.96), (AV, 0.04)], 0.90, 0.05)[0]
    assert not sc.ani_entry(sdb, [], 0.90, 0.05)[0]


def test_ani_species_margin(sdb) -> None:
    def grp() -> sc.SpeciesCallResult:
        return sc.SpeciesCallResult(call="Mycobacterium avium complex", category="B", group="MAC")

    m = {**PARAMS, "species.ani_species_margin_pp": "0.5"}
    a = sc.wgs_final(sdb, grp(), _ani((AV, 99.2), (IN, 98.6)), m)
    assert (a.call, a.category, a.group) == (AV, "A", "MAC")  # next species 0.6 %p lower: species
    b = sc.wgs_final(sdb, grp(), _ani((AV, 99.2), (IN, 98.9)), m)
    assert (b.call, b.category, b.group) == ("Mycobacterium avium complex", "B", "MAC")
    assert b.notes[0].startswith("ANI within 0.5 %p of the best: Mycobacterium avium 99.20%")
    c = sc.wgs_final(sdb, grp(), _ani((AV, 99.2), (IN, 98.6)), PARAMS)  # margin none: two species > 96%
    assert (c.call, c.category) == ("Mycobacterium avium complex", "B")
    d = sc.wgs_final(
        sdb, sc.SpeciesCallResult(call=AV, category="A", group="MAC"), _ani((AV, 99.0), (KA, 98.8)), m
    )
    assert (d.call, d.category) == ("Not determined", "D") and "different groups" in d.notes[-1]
    e = sc.wgs_final(sdb, grp(), _ani((AV, 96.3), (IN, 95.9)), m)  # within the margin, the next below 96%
    assert (e.call, e.category) == ("Mycobacterium avium complex", "B")
    assert sc.margin_value("none") is None and sc.margin_value(" 0.5 ") == 0.5
    for bad in ("x", "-1"):
        with pytest.raises(ConfigError):
            sc.margin_value(bad)
    rows = _ani((AV, 99.2), (AV, 99.0), (IN, 98.0), (CH, 97.0))
    assert [sc.ani_label(r) for r in sc.best_per_label(rows, 2)] == [AV, IN]


def test_mixture_display() -> None:
    res = [
        _r("rpoB", "primary", "species", (AV,), [(AV, 100)], {AV: 900, KA: 100}),
        _r("hsp65", "primary", "species", (AV,), [(AV, 100)], {AV: 950, KA: 50}),
        _r("ITS", "primary", "species", (AV,), [(AV, 100)], {AV: 90, PE: 10}),
        _r("rrs", "supporting", "group", ("MAC",), [(AV, 100)], {AV: 70, PE: 30}),
    ]
    rows, second = sc.panel_mixture(res, {AV}, PARAMS)
    by = {r["species"]: r["level"] for r in rows}
    assert by == {KA: "co-detection", PE: "low-level signal"}  # ITS + rrs = one rrn unit
    assert second.startswith(f"{KA} (co-detection, ")
    rows, second = sc.wgs_mixture([(AV, 0.93), (KA, 0.06), (PE, 0.003), (FO, 0.001)], {AV}, PARAMS)
    assert [(r["species"], r["level"]) for r in rows] == [(KA, "reported"), (PE, "low-level")]


def test_amp_report_policy_and_erm41_column(sdb) -> None:
    """§91: Amp reports A (species), B (group name), E as before, else 'Species not determinable by this
    assay' (category kept); non-MTBC samples get the fixed note. erm41 is not in the evidence; its state is
    Species_erm41_state."""
    cases = [
        (sc.SpeciesCallResult(call=KA, category="A", group="MKC"), KA),
        (sc.SpeciesCallResult(call=KA, category="B", group="MKC"), "Mycobacterium kansasii complex"),
        (sc.SpeciesCallResult(call="Mycobacterium sp.", category="C"), sc.AMP_NOT_DETERMINABLE),
        (sc.SpeciesCallResult(call="Not determined", category="D"), sc.AMP_NOT_DETERMINABLE),
        (sc.SpeciesCallResult(), sc.AMP_NOT_DETERMINABLE),
    ]
    for out, call in cases:
        cat = out.category
        sc.amp_report_policy(sdb, out, False)
        assert (out.call, out.category, out.notes) == (call, cat, [sc.AMP_NTM_NOTE])
    e = sc.SpeciesCallResult(call=sc.MTBC_NAME, category="E", group="MTBC")
    sc.amp_report_policy(sdb, e, True)
    assert (e.call, e.notes) == (sc.MTBC_NAME, [])
    res = [
        _r("rpoB", "primary", "species", (AB,), [(AB, 100)]),
        _r("hsp65", "primary", "species", (AB,), [(AB, 100)]),
        _r("erm41", "wgs_only", "species", (AB,), [(AB, 100)]),
    ]
    out = sc.locus_category(sdb, "WGS", res, PARAMS)
    assert "erm41" not in out.evidence and out.evidence.startswith("rpoB:species")
    out.erm41, out.erm41_function = "full", "functional (T28)"
    f = out.fields()
    assert f["Species_erm41_state"] == "full, functional (T28)" and list(f)[7] == "Species_erm41_state"
    assert sc.erm41_text("absent", "-") == "absent" and sc.erm41_text("-", "-") == "-"


def test_mtbc_is_one_entry_in_the_mixture_display(sdb, tmp_path: Path) -> None:
    """§91: rows of the taxid 77643 subtree are one 'Mycobacterium tuberculosis complex' entry, not shown
    for an MTBC call."""
    from gma_core.interpret.species_stages import bracken_species

    tb, can = "Mycobacterium tuberculosis", "Mycobacterium canetti"
    path = tmp_path / "b.tsv"
    head = "\t".join(
        ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads", "added_reads", "new_est_reads"]
        + ["fraction_total_reads"]
    )
    head += "\n"
    rows = [(AV, 1764, 0.94), (tb, 1773, 0.003), (can, 78331, 0.002), (KA, 1768, 0.055)]
    path.write_text(head + "".join(f"{n}\t{i}\tS\t1\t0\t1\t{f}\n" for n, i, f in rows))
    br = bracken_species(path, sdb, frozenset({"77643", "1773", "78331"}))
    assert br == [(AV, 0.94), (KA, 0.055), (sc.MTBC_NAME, pytest.approx(0.005))]
    mix, second = sc.wgs_mixture(br, {AV}, PARAMS, frozenset({tb, can}))
    assert [(m["species"], m["level"]) for m in mix] == [(KA, "reported"), (sc.MTBC_NAME, "low-level")]
    assert sc.wgs_mixture(br, {sc.MTBC_NAME}, PARAMS, frozenset({tb, can}))[0][0]["species"] == AV
    assert [m["species"] for m in sc.wgs_mixture(br, {tb}, PARAMS, frozenset({tb, can}))[0]] == [AV, KA]
    res = [
        _r("rpoB", "primary", "species", (AV,), [(AV, 100)], {AV: 900, tb: 60, can: 40}),
        _r("hsp65", "primary", "species", (AV,), [(AV, 100)], {AV: 940, tb: 30, can: 30}),
    ]
    mix, second = sc.panel_mixture(res, {AV}, PARAMS, frozenset({tb, can}))
    assert [(m["species"], m["level"]) for m in mix] == [(sc.MTBC_NAME, "co-detection")]  # 10% and 6%
    assert sc.panel_mixture(res, {tb}, PARAMS, frozenset({tb, can}))[0][0]["species"] == AV


def test_consensus_parsing() -> None:
    cons = "ACGT+G+GTNNNNAC*TACGTACG"
    cols = sl.reference_columns(cons)
    assert len(cols) == 20 and cols[3] == ("T", "GG") and cols[11] == ("*", "")
    segs, covered = sl.parse_consensus(cons, [(1, 20)], 1)  # N at 6-9 splits; '*' is covered, no base
    assert covered == 16 and segs == [("ACGTGGT", 5), ("ACTACGTACG", 11)]
    segs, covered = sl.parse_consensus(cons, [(2, 4), (12, 14)], 1)
    assert segs == [("CGTGG", 3), ("TA", 3)] and covered == 6
    assert sl.parse_consensus(cons, [(1, 20)], 8) == ([("ACTACGTACG", 11)], 16)


def test_locus_only_a_note_and_single_reference_limitation(sdb) -> None:
    """§93-1: A from the locus intersection rule (not decided by ANI) gets the note; the limitation row is
    written when the species has one gma_sdb reference genome. Categories and species are not changed."""
    p = {**PARAMS, "species.locus_intersection_rule": "L2R"}
    rpob = [
        _r("rpoB", "primary", "species", (KA,), [(KA, 99.8), (PE, 98.2)]),
        _r("hsp65", "primary", "group", ("MKC",), [(KA, 99.2), (PE, 99.0)]),
        _r("ITS", "primary", "ambiguous", (KA, PE), [(KA, 100.0), (PE, 99.5)]),
    ]
    loc = sc.locus_category(sdb, "Hyb", rpob, p)
    before = (loc.call, loc.category, loc.group)
    assert before == (KA, "A", "MKC")
    assert sc.locus_only_a(loc.category, loc.notes, loc, None, p)  # panel: no ANI
    assert (loc.call, loc.category, loc.group) == before
    assert sc.single_reference_rows(sdb, KA) == [
        {"Topic": "Species_reference",
         "Limitation": "Single reference genome in gma_sdb for Mycobacterium kansasii"}]
    assert ";" not in sc.LOCUS_ONLY_NOTE and ";" not in sc.SINGLE_REFERENCE
    # WGS: ANI above the species minimum decides the A call -> no note; hold band -> locus category -> note
    wgs = sc.wgs_final(sdb, sc.SpeciesCallResult(call=KA, category="A", group="MKC"), _ani((KA, 98.0)), p)
    assert wgs.category == "A" and not sc.locus_only_a("A", loc.notes, wgs, _ani((KA, 98.0)), p)
    hold = sc.wgs_final(sdb, sc.SpeciesCallResult(call=KA, category="A", group="MKC"), _ani((KA, 95.5)), p)
    assert hold.category == "A" and sc.locus_only_a("A", loc.notes, hold, _ani((KA, 95.5)), p)
    # A by two primary loci at species level (no intersection rule note) -> no note
    two = [rpob[0], _r("hsp65", "primary", "species", (KA,), [(KA, 99.5), (PE, 98.0)]), rpob[2]]
    out2 = sc.locus_category(sdb, "Hyb", two, p)
    assert out2.category == "A" and not sc.locus_only_a(out2.category, out2.notes, out2, None, p)
    # several references: no limitation row
    assert sc.reference_count(sdb, IN) == 2 and sc.single_reference_rows(sdb, IN) == []
    assert sc.reference_count(sdb, AB) == 3 and sc.single_reference_rows(sdb, AB) == []


def test_single_locus_d_note(sdb) -> None:
    """v2.1 V21-10: a D from one primary locus says so (not 'Primary loci point to different groups')."""
    d = sc.locus_category(sdb, "Hyb", [_r("rpoB", "primary", "ambiguous", (AV, KA), [(AV, 100), (KA, 100)]),
                                       _r("hsp65", "primary", "not_assessable", (), [])], PARAMS)
    assert (d.call, d.category) == ("Not determined", "D")
    assert d.notes == [f"One primary locus (rpoB {AV}/{KA}): no group of the database holds its candidates"]
    two = sc.locus_category(sdb, "Hyb", [_r("rpoB", "primary", "ambiguous", (AV, KA), [(AV, 100), (KA, 100)]),
                                         _r("hsp65", "primary", "species", (KA,), [(KA, 100)])], PARAMS)
    assert two.category != "D" or two.notes[0].startswith("Primary loci point to different groups")


def _tables(results):
    return sl.locus_rows(results), sl.identity_rows(results), sl.read_rows(results)


def test_hierarchy_levels_and_criteria(sdb) -> None:
    """v2.1 hierarchical species report: scores per level; empty criteria keep the v2.0 call; criteria pick
    the deepest level that meets them."""
    from gma_core.species import hierarchy as hy

    res = [
        _r("rpoB", "primary", "species", (IN,), [(IN, 100), (AV, 97.5)], {IN: 90, AV: 10}, pairs=100),
        _r("hsp65", "primary", "species", (IN,), [(IN, 99.8), (AV, 98.9)], {IN: 60}, pairs=60),
        # a group-level result names its group, as loci.judge_locus writes it (taxa = group id; the test
        # before 12-01 used the member species here and so missed the group-id case)
        _r("ITS", "primary", "group", ("MAC",), [(AV, 99.0), (IN, 99.0), (KA, 90.0)], {"ambiguous": 40},
           pairs=40),
    ]
    loci, ids, reads = _tables(res)
    none = {lv: "" for lv in hy.LEVELS}
    h = hy.build(loci, ids, reads, sdb, "Hyb", "Mycobacterium avium complex", "B", "MAC", none)
    assert (h.call, h.category, h.group, h.level) == ("Mycobacterium avium complex", "B", "MAC", "group")
    sp = h.scores["species"]
    assert (sp.name, sp.loci, sp.assessed, sp.depth) == (IN, 2, 3, 60)
    assert sp.margin == pytest.approx(0.9) and sp.reads == pytest.approx(150 / 160)
    gr = h.scores["group"]
    assert (gr.name, gr.loci, gr.depth) == ("Mycobacterium avium complex", 3, 40)
    assert gr.margin == pytest.approx(9.0)  # ITS: best member 99.0 - best outside 90.0
    cols = h.columns()
    assert cols["Species_level"] == "group"
    assert cols["Species_candidates"].startswith(f"species {IN} (loci 2/3")
    h2 = hy.build(loci, ids, reads, sdb, "Hyb", "Mycobacterium avium complex", "B", "MAC",
                  {**none, "species": "loci>=2;margin>=0.5;reads>=0.9"})
    assert (h2.call, h2.category, h2.group, h2.level) == (IN, "A", "MAC", "species")
    h3 = hy.build(loci, ids, reads, sdb, "Hyb", "Mycobacterium avium complex", "B", "MAC",
                  {"group": "loci>=3", "species": "loci>=3", "subspecies": ""})
    assert (h3.call, h3.category, h3.level) == ("Mycobacterium avium complex", "B", "group")
    h4 = hy.build(loci, ids, reads, sdb, "Hyb", IN, "A", "MAC",
                  {"group": "loci>=4", "species": "loci>=4", "subspecies": ""})
    assert (h4.call, h4.category, h4.note) == ("Mycobacterium sp.", "C", hy.CRITERIA_NOT_MET)
    with pytest.raises(ValueError):
        hy.parse_criteria("identity>=99")


def test_hierarchy_group_result_locus(sdb) -> None:
    """v2.1 fix (PI 12-01 am): a group-level locus result (taxa = the gma_sdb group id) supports the group
    candidate (that group, or a group whose species all lie in it); the species level counts species results
    only (the definition of the T1 species ROC); criteria group loci>=1 / species loci>=2 (Hyb profile of
    candidate 4, PI 11-30; option 1 in test_hierarchy_support_ratio); empty criteria (cand0) keep the v2.0.1
    call."""
    import dataclasses

    from gma_core.species import hierarchy as hy
    from gma_core.species.sdb import Group

    mac = "Mycobacterium avium complex"
    crit = {"group": "loci>=1", "species": "loci>=2", "subspecies": ""}  # option 2 (PI 11-30, until 12-01)
    none = {lv: "" for lv in hy.LEVELS}
    # the engine writes a group-level locus result with the group id
    tie = [sl.SpeciesIdentity(AV, "a", 99.5, 1.0), sl.SpeciesIdentity(IN, "b", 99.5, 1.0)]
    assert sl.judge_locus(sdb, "Hyb", "rpoB", tie)[:2] == ("group", ("MAC",))
    grp = ("ITS", "primary", "group", ("MAC",), [(AV, 99.0), (IN, 99.0), (KA, 90.0)])

    # one group-result locus: group loci 1 meets loci>=1 (before the fix: 0 -> 'Mycobacterium sp.', C)
    one = [_r(*grp, {"group:MAC": 80}), _r("hsp65", "primary", "not_assessable", (), [])]
    loci, ids, reads = _tables(one)
    assert loci[0]["taxa"] == "MAC"
    h = hy.build(loci, ids, reads, sdb, "Hyb", mac, "B", "MAC", crit)
    gr = h.scores["group"]
    assert (gr.name, gr.loci, gr.assessed, gr.depth, gr.met) == (mac, 1, 1, 100, True)
    assert gr.reads == pytest.approx(0.8) and gr.margin == pytest.approx(9.0)
    assert h.scores["species"].loci == 0
    assert (h.call, h.category, h.group, h.level, h.note) == (mac, "B", "MAC", "group", "")
    assert h.columns()["Species_level_score"].startswith(f"group {mac} (loci 1/1,")

    # a group whose species all lie in the candidate group supports it; a group outside it does not
    avin = Group("AVIN", "test group", frozenset({AV, IN}), "all", "test", "")
    sdb2 = dataclasses.replace(sdb, groups=[*sdb.groups, avin])
    nested = [_r("ITS", "primary", "group", ("AVIN",), [(AV, 99.0), (IN, 99.0), (KA, 90.0)]),
              _r("rpoB", "primary", "group", ("MKC",), [(KA, 99.0), (PE, 99.0), (AV, 90.0)])]
    h = hy.build(*_tables(nested), sdb2, "Hyb", mac, "B", "MAC", crit)
    assert (h.scores["group"].loci, h.scores["group"].assessed) == (1, 2)

    # species loci>=2 boundary: two species-result loci meet it; one does not (a group-result locus does not
    # count for the species), and then the group level decides
    s1 = _r("rpoB", "primary", "species", (IN,), [(IN, 100), (AV, 97.5)])
    s2 = _r("hsp65", "primary", "species", (IN,), [(IN, 99.8), (AV, 98.9)])
    h = hy.build(*_tables([s1, s2, _r(*grp)]), sdb, "Hyb", mac, "B", "MAC", crit)
    assert (h.scores["species"].loci, h.scores["group"].loci) == (2, 3)
    assert (h.call, h.category, h.group, h.level) == (IN, "A", "MAC", "species")
    h = hy.build(*_tables([s2, _r(*grp)]), sdb, "Hyb", IN, "A", "MAC", crit)
    assert (h.scores["species"].loci, h.scores["group"].loci) == (1, 2)
    assert (h.call, h.category, h.group, h.level) == (mac, "B", "MAC", "group")

    # empty criteria (cand0; WGS and Amp profiles): the v2.0.1 call of the same locus results, unchanged
    for res in (one, nested, [s1, s2, _r(*grp)], [s2, _r(*grp)], [s1, s2]):
        db = sdb2 if res is nested else sdb
        v20 = sc.locus_category(db, "Hyb", res, PARAMS)
        h = hy.build(*_tables(res), db, "Hyb", v20.call, v20.category, v20.group, none)
        assert (h.call, h.category, h.group, h.note) == (v20.call, v20.category, v20.group, "")
        assert h.level == hy._v20_level(v20.call, v20.category)


def test_hierarchy_support_ratio(sdb) -> None:
    """v2.1 Hyb species criterion option 1 (PI 12-01 am): support_ratio = supporting / assessed primary loci
    (the 'support' score of the species ROC analysis: assessed = primary loci with a result, 0
    when none); boundaries with 1, 2 and 3 assessed loci; empty criteria keep the v2.0.1 call."""
    from gma_core.species import hierarchy as hy

    mac = "Mycobacterium avium complex"
    crit = {"group": "loci>=1", "species": "support_ratio>=0.5", "subspecies": ""}  # Hyb profile (PI 12-01)
    none = {lv: "" for lv in hy.LEVELS}
    assert hy.parse_criteria("support_ratio>=0.5;loci>=1") == [("support_ratio", ">=", 0.5),
                                                                ("loci", ">=", 1.0)]
    assert hy.LevelScore("species", IN, loci=0, assessed=0).support_ratio == 0.0

    def inr(locus: str) -> sl.LocusResult:  # supports the species candidate (and its group MAC)
        return _r(locus, "primary", "species", (IN,), [(IN, 100.0), (AV, 97.0)])

    def kan(locus: str) -> sl.LocusResult:  # another species, outside MAC
        return _r(locus, "primary", "species", (KA,), [(KA, 99.5), (IN, 97.0)])

    def na(locus: str) -> sl.LocusResult:  # no result: not assessed
        return _r(locus, "primary", "not_assessable", (), [])

    mkc = _r("ITS", "primary", "group", ("MKC",), [(KA, 99.0), (PE, 99.0), (IN, 90.0)])
    cases = [  # locus results, (species loci, assessed), expected (call, category, level)
        ([inr("rpoB"), na("hsp65"), na("ITS")], (1, 1), (IN, "A", "species")),  # 1/1 = 1.0
        ([inr("rpoB"), kan("hsp65"), na("ITS")], (1, 2), (IN, "A", "species")),  # 1/2 = 0.5, boundary met
        ([inr("rpoB"), kan("hsp65"), mkc], (1, 3), (mac, "B", "group")),  # 1/3 < 0.5 -> group (MAC loci 1)
        ([inr("rpoB"), inr("hsp65"), kan("ITS")], (2, 3), (IN, "A", "species")),  # 2/3 >= 0.5
    ]
    for res, (n, a), want in cases:
        h = hy.build(*_tables(res), sdb, "Hyb", IN, "A", "MAC", crit)
        s = h.scores["species"]
        assert (s.name, s.loci, s.assessed) == (IN, n, a)
        assert s.support_ratio == pytest.approx(n / a)
        assert (h.call, h.category, h.level) == want
    # the bound is inclusive with >=, not with >
    res = cases[1][0]
    h = hy.build(*_tables(res), sdb, "Hyb", IN, "A", "MAC", {**crit, "species": "support_ratio>0.5"})
    assert (h.call, h.category, h.level) == (mac, "B", "group")
    # empty criteria (cand0; WGS and Amp profiles): the v2.0.1 call of the same locus results, unchanged
    for res, _, _ in cases:
        v20 = sc.locus_category(sdb, "Hyb", res, PARAMS)
        h = hy.build(*_tables(res), sdb, "Hyb", v20.call, v20.category, v20.group, none)
        assert (h.call, h.category, h.group, h.note) == (v20.call, v20.category, v20.group, "")
        assert h.level == hy._v20_level(v20.call, v20.category)


def test_not_in_database_rule(sdb) -> None:
    """v2.1: no primary locus at its species threshold -> 'Mycobacterium sp.', nearest group, low confidence
    (switch species.not_in_database_rule; off: the v2.0 genus note)."""
    res = [_r("rpoB", "primary", "below_threshold", (AV,), [(AV, 96.0)]),
           _r("hsp65", "primary", "below_threshold", (AV,), [(AV, 95.0)]),
           _r("rrs", "supporting", "species", (AV,), [(AV, 99.5)])]
    off = sc.locus_category(sdb, "Hyb", res, PARAMS)
    assert off.confidence == "-" and NOT_IN_DB not in ";".join(off.notes)
    on = sc.locus_category(sdb, "Hyb", res, {**PARAMS, "species.not_in_database_rule": True})
    assert (on.call, on.category, on.confidence) == ("Mycobacterium sp.", "C", "low")
    assert on.notes == ["Possible species not in database (nearest group Mycobacterium avium complex)"]
    assert on.fields()["Species_confidence"] == "low"


NOT_IN_DB = "Possible species not in database"


def test_wgs_not_in_database_rule(sdb) -> None:
    """v2.2 registration 3.4 (WGS, species.not_in_database_rule): the locus category stays v2.1 and keeps the
    note for the final call; best ANI below species.ani_hold_min -> C, low, the ANI note (any locus category);
    the hold band and ANI above the species minimum are unchanged; no ANI because the entry failed and no
    primary locus at species level -> the locus note; rule off = v2.1."""
    on_p = {**PARAMS, "species.not_in_database_rule": True}
    res = [_r("rpoB", "primary", "below_threshold", (AV,), [(AV, 96.0)]),
           _r("hsp65", "primary", "below_threshold", (AV,), [(AV, 95.0)]),
           _r("rrs", "supporting", "species", (AV,), [(AV, 99.5)])]
    off = sc.locus_category(sdb, "WGS", res, PARAMS)
    on = sc.locus_category(sdb, "WGS", res, on_p)
    assert (on.call, on.category, on.notes, on.confidence) == (
        off.call, off.category, off.notes, off.confidence)
    assert off.not_in_database == "" and on.not_in_database.startswith(f"{NOT_IN_DB} (nearest ")
    assert "not_in_database" not in on.fields()

    def loc(call: str, cat: str, group: str = "-") -> sc.SpeciesCallResult:
        return sc.SpeciesCallResult(call=call, category=cat, group=group, notes=["locus note"])

    for start in ((AV, "A", "MAC"), ("Mycobacterium sp.", "C", "-"), ("Not determined", "D", "-")):
        r = sc.wgs_final(sdb, loc(*start), _ani((f"{AB} subsp. massiliense", 93.456), (KA, 80.0)), on_p)
        assert (r.call, r.category, r.group, r.confidence) == ("Mycobacterium sp.", "C", "-", "low")
        assert r.notes == ["locus note", f"{NOT_IN_DB} (nearest {AB}, ANI 93.46%)"]
    v21 = sc.wgs_final(sdb, loc("Mycobacterium sp.", "C"), _ani((AV, 93.0)), PARAMS)
    assert v21.category == "D" and "novel" in v21.notes[-1]
    for a in (95.0, 95.5, 96.0, 99.0):  # 95 is not below the hold minimum
        assert sc.wgs_final(sdb, loc(AV, "A", "MAC"), _ani((AV, a)), on_p) == sc.wgs_final(
            sdb, loc(AV, "A", "MAC"), _ani((AV, a)), PARAMS)

    o = loc("Not determined", "D")
    sc.wgs_not_in_database(o, on.not_in_database, False, on_p)
    assert (o.call, o.category, o.group, o.confidence) == ("Mycobacterium sp.", "C", "-", "low")
    assert o.notes == ["locus note", on.not_in_database]
    for note, entry_ok, p in ((on.not_in_database, True, on_p), ("", False, on_p),
                              (on.not_in_database, False, PARAMS)):
        o = loc("Not determined", "D")
        sc.wgs_not_in_database(o, note, entry_ok, p)
        assert o == loc("Not determined", "D")
