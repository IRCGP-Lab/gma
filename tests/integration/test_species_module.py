"""Species module on the fixture gma_sdb (TASK step 10, 3-7): single species, group, mixture (co-detection,
low-level signal), low depth, a locus covered in part, abscessus panel setting, Amp scope, WGS second round
with ANI on and off, erm(41), the WGS round-2 trigger of MTBC samples and determinism (jobs 1 and 8), the Amp
reporting policy (§91).
Synthetic reads (wgsim, fixed seeds) from the fixture mini genomes; no environment variable is read."""

from __future__ import annotations

import gzip

import pytest
from conftest import require_tools
from species_support import REF, build_fixture_db, make_sample, panel_template, run_species, species_of

from gma_core.species.sdb import load_sdb

pytestmark = pytest.mark.integration
AV, KA, AB = "Mycobacterium avium subsp. avium", "Mycobacterium kansasii", "Mycobacterium abscessus"
CH = "Mycobacterium intracellulare subsp. chimaera"
MAC = "Mycobacterium avium complex"


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory):
    require_tools(
        "kraken2-build", "bracken-build", "kraken2", "bracken", "minimap2", "samtools", "blastn", "wgsim"
    )
    root = tmp_path_factory.mktemp("species")
    sdb = load_sdb(build_fixture_db(root / "sdb"))
    tpl = {}
    for k, acc in REF.items():
        tpl[k] = root / f"tpl_{k}.fa"
        panel_template(sdb.path, acc, tpl[k])
    tpl["avium_cut"] = root / "tpl_avium_cut.fa"
    panel_template(sdb.path, REF["avium"], tpl["avium_cut"], cut={"rpoB": (1800, 2700)})
    nt = [("Mycobacterium avium", 0.95)]
    panels = {
        "P_AVIUM": [(tpl["avium"], 3000, 1)],
        "P_CHIM": [(tpl["chimaera"], 3000, 2)],
        "P_MIX": [(tpl["avium"], 2700, 3), (tpl["kansasii"], 300, 4)],
        "P_LOWMIX": [(tpl["avium"], 2940, 5), (tpl["kansasii"], 60, 6)],
        "P_LOWDEPTH": [(tpl["avium"], 25, 7)],
        "P_PARTIAL": [(tpl["avium_cut"], 3000, 8)],
        "P_MASS": [(tpl["massiliense"], 3000, 9)],
    }
    for s, parts in panels.items():
        make_sample(root, s, parts, nt)
    return root, sdb, panels


def test_panel_calls(world) -> None:
    root, sdb, panels = world
    out = root / "hyb_j1"
    run_species(root, "Hyb", sdb, list(panels), out, jobs=1)
    sp = {s: species_of(out, s) for s in panels}
    assert (sp["P_AVIUM"]["Species_call"], sp["P_AVIUM"]["Species_category"]) == (AV, "A")
    assert sp["P_AVIUM"]["Species_second"] == "-" and sp["P_AVIUM"]["Species_ANI"] == "-"
    # rpoB / hsp65 cannot separate the two intracellulare taxa (species level); ITS supports chimaera
    assert (sp["P_CHIM"]["Species_call"], sp["P_CHIM"]["Species_category"]) == (CH, "A")
    assert f"ITS:species {CH}" in sp["P_CHIM"]["Species_evidence"]
    assert "rpoB:species Mycobacterium intracellulare " in sp["P_CHIM"]["Species_evidence"]
    assert sp["P_MIX"]["Species_call"] == AV and sp["P_MIX"]["Species_second"].startswith(
        f"{KA} (co-detection"
    )
    assert sp["P_LOWMIX"]["Species_call"] == AV
    assert sp["P_LOWMIX"]["Species_second"].startswith(f"{KA} (low-level signal")
    assert (sp["P_LOWDEPTH"]["Species_category"], sp["P_LOWDEPTH"]["Species_call"]) == ("-", "Not determined")
    assert sp["P_LOWDEPTH"]["Species_second"] == "-"  # the main organism is not a mixture
    assert (sp["P_PARTIAL"]["Species_call"], sp["P_PARTIAL"]["Species_category"]) == (AV, "A")
    loci = (out / "11_Species" / "P_PARTIAL.loci.tsv").read_text().splitlines()
    rpob = dict(
        zip(loci[0].split("\t"), next(x for x in loci if x.startswith("rpoB\t")).split("\t"), strict=True)
    )
    assert rpob["result"] == "not_assessable" and "aligned length ratio below 0.9" in rpob["reason"]
    # engine default false (this helper has no assay profile; the gmahyb profile sets true in v2.1,
    # test_profiles_subspecies_default below)
    assert (sp["P_MASS"]["Species_call"], sp["P_MASS"]["abscessus_subspecies_candidate"]) == (
        AB,
        "subsp. massiliense",
    )
    assert "recorded only" in sp["P_MASS"]["Species_note"] and sp["P_MASS"]["erm41_state"] == "-"
    detail = (out / "11_Species" / "P_MIX.species_detail.tsv").read_text()
    assert (
        "locus_reads\trpoB;Mycobacterium kansasii" in detail and "mixture\tMycobacterium kansasii" in detail
    )
    # v2.2 report layer: the level scores of the hierarchical report (criteria empty here: as the v2.0 call)
    levels = (out / "11_Species" / "P_CHIM.species_levels.tsv").read_text().splitlines()
    head = levels[0].split("\t")
    assert head == ["level", "candidate", "loci", "assessed", "support_ratio", "margin", "depth", "reads",
                    "criteria", "met", "final"]
    rows = {x.split("\t")[0]: dict(zip(head, x.split("\t"), strict=True)) for x in levels[1:]}
    assert list(rows) == ["group", "species", "subspecies"]
    assert (rows["subspecies"]["candidate"], rows["subspecies"]["met"], rows["subspecies"]["final"]) == (
        CH, "yes", "yes"
    )
    assert rows["species"]["candidate"] == "Mycobacterium intracellulare" and rows["species"]["met"] == "yes"
    assert rows["group"]["criteria"] == "as v2.0" and rows["group"]["final"] == "no"
    assert sp["P_CHIM"]["Species_level"] == "subspecies"
    shown = root / "hyb_show"
    run_species(
        root, "Hyb", sdb, ["P_MASS"], shown, sets={"species.report_abscessus_subspecies_panel": "true"}
    )
    on = species_of(shown, "P_MASS")
    assert on["Species_call"] == f"{AB} subsp. massiliense" and on["erm41_state"] == "-"


def test_profiles_subspecies_default() -> None:
    """v2.1 (PI 11-29): Hyb reports the M. abscessus subspecies by default; Amp keeps the engine default
    false; WGS reports it regardless of the setting."""
    import tomllib
    from importlib import resources

    def default(pkg: str):
        with resources.files(pkg).joinpath("profile.toml").open("rb") as h:
            return tomllib.load(h)["defaults"].get("species.report_abscessus_subspecies_panel")

    assert default("gmahyb") is True
    assert default("gmaamp") is None and default("gmawgs") is None


def test_panel_determinism_jobs_1_and_8(world) -> None:
    root, sdb, panels = world
    a, b = root / "det_j1", root / "det_j8"
    run_species(root, "Hyb", sdb, list(panels), a, jobs=1)
    run_species(root, "Hyb", sdb, list(panels), b, jobs=8)
    files = sorted(p.relative_to(a) for p in (a / "11_Species").rglob("*") if p.is_file())
    assert len(files) == 9 * len(panels)  # with <s>.limitations.tsv and (v2.2) <s>.species_levels.tsv
    assert all((a / f).read_bytes() == (b / f).read_bytes() for f in files)


def test_amp_uses_insert_ranges(world) -> None:
    root, sdb, _ = world
    out = root / "amp"
    run_species(root, "Amp", sdb, ["P_AVIUM"], out)
    loci = (out / "11_Species" / "P_AVIUM.loci.tsv").read_text().splitlines()
    rows = {r.split("\t")[0]: dict(zip(loci[0].split("\t"), r.split("\t"), strict=True)) for r in loci[1:]}
    allele = next(a for a in sdb.alleles["rpoB"] if a.ref_id == REF["avium"])
    region = allele.region("Amp", True)
    assert int(rows["rpoB"]["region_length"]) == sum(e - s + 1 for s, e in region) < 720
    sp = species_of(out, "P_AVIUM")
    assert sp["Species_category"] in ("A", "B") and sp["Species_call"] in (AV, "Mycobacterium avium complex")
    assert sp["Species_note"].endswith(
        "Species identification of non-tuberculous mycobacteria: WGS or Hyb recommended"
    )


@pytest.fixture(scope="module")
def wgs(world):
    require_tools("skesa", "skani")
    root, sdb, _ = world
    genome = {}
    for k in ("avium", "massiliense", "chimaera", "kansasii"):
        genome[k] = root / f"g_{k}.fa"
        with gzip.open(sdb.path / "genomes" / f"{REF[k]}.fna.gz", "rt") as h:
            genome[k].write_text(h.read())
    samples = {
        "W_AVIUM": ([(genome["avium"], 9000, 21)], [("Mycobacterium avium", 0.97)], 1764),
        "W_MASS": ([(genome["massiliense"], 9000, 22)], [(AB, 0.97)], 36809),
        "W_CHIM": ([(genome["chimaera"], 9000, 23)], [("Mycobacterium intracellulare", 0.97)], 1767),
        "W_MIX": (
            [(genome["avium"], 8500, 24), (genome["kansasii"], 500, 25)],
            [("Mycobacterium avium", 0.9)],
            1764,
        ),
    }
    for s, (parts, br, tx) in samples.items():
        make_sample(root, s, parts, br, kraken_taxid=tx, prefix=s)
    return root, sdb, list(samples)


def test_wgs_second_round_with_and_without_ani(wgs) -> None:
    root, sdb, samples = wgs
    on, off = root / "wgs_on", root / "wgs_off"
    run_species(root, "WGS", sdb, samples, on)
    sp = {s: species_of(on, s) for s in samples}
    assert (sp["W_AVIUM"]["Species_call"], sp["W_AVIUM"]["Species_category"]) == (AV, "A")
    assert sp["W_AVIUM"]["Species_ANI"].startswith(f"{AV} 100.00% ")
    assert sp["W_MASS"]["Species_call"] == f"{AB} subsp. massiliense"
    assert (sp["W_MASS"]["erm41_state"], sp["W_MASS"]["erm41_function"]) == (
        "truncated",
        "non-functional (truncated)",
    )
    assert sp["W_MASS"]["Species_erm41_state"] == "truncated, non-functional (truncated)"
    assert "erm41" not in sp["W_MASS"]["Species_evidence"] and "erm(41)" not in sp["W_MASS"]["Species_note"]
    assert (sp["W_CHIM"]["Species_call"], sp["W_CHIM"]["Species_category"]) == (CH, "A")
    assert sp["W_MIX"]["Species_second"].startswith(f"{KA} (reported, ")
    assert (on / "cache" / "species_ani" / "W_AVIUM" / "contigs.fa").is_file()  # cache, not a stage output
    run_species(root, "WGS", sdb, samples, off, sets={"species.ani_enabled": "false"})
    assert all(species_of(off, s)["Species_ANI"] == "-" for s in samples)
    assert species_of(off, "W_AVIUM")["Species_call"] == AV  # locus category without ANI


def test_wgs_not_in_database_rule_through_the_stages(wgs) -> None:
    """v2.2 registration 3.4 through the species stages: with the rule on, a sample with ANI above the species
    minimum (the synthetic samples come from database genomes) is unchanged; a sample without ANI (entry
    failed) whose loci give A or B is unchanged, any other becomes 'Mycobacterium sp.' (C, low) with the
    locus note."""
    root, sdb, samples = wgs
    off, on = root / "nid_off", root / "nid_on"
    run_species(root, "WGS", sdb, samples, off)
    run_species(root, "WGS", sdb, samples, on, sets={"species.not_in_database_rule": "true"})
    for s in samples:
        a, b = species_of(off, s), species_of(on, s)
        assert a["Species_ANI"] == b["Species_ANI"]
        if a["Species_ANI"] != "-":
            assert float(a["Species_ANI"].split("% ")[0].rsplit(" ", 1)[1]) > 96.0 and a == b
        elif a["Species_category"] in ("A", "B"):
            assert a == b
        else:
            assert (b["Species_call"], b["Species_category"], b["Species_confidence"]) == (
                "Mycobacterium sp.", "C", "low")
            assert "Possible species not in database (nearest " in b["Species_note"]


@pytest.mark.parametrize(("fraction", "applies"), [(0.001, False), (0.003, True)])
def test_wgs_round2_trigger_of_mtbc_samples(world, fraction: float, applies: bool) -> None:
    root, sdb, _ = world
    name = f"M_{int(fraction * 1000)}"
    tpl = root / "tpl_tuberculosis.fa"
    make_sample(
        root,
        name,
        [(tpl, 200, 31)],
        [("Mycobacterium tuberculosis", 0.99), ("Mycobacterium avium", fraction)],
        kraken_taxid=1773,
        prefix=name,
    )
    out = root / f"trig_{name}"
    res = run_species(root, "WGS", sdb, [name], out, with_call=False)
    st = {r.stage: (r.status, r.message) for r in res}
    assert (st["species_reads"][0] == "executed") == applies
    assert st["species_ani"][0] == "not_applicable" and "MTBC sample" in (
        st["species_ani"][1] if applies else "MTBC sample"
    )
    if not applies:
        assert "non-MTBC Mycobacteriaceae fraction 0.001000 < 0.002" in st["species_reads"][1]
