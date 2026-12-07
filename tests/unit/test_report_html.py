"""v2.2 report HTML from a synthetic finished run folder (layout spec v1): self-contained, deterministic, the
17 summary circles in order, the section 1 rows, the depth warning, and the non-MTBC page."""

import csv
import json
import re

import pytest

from gma_core.report.content import SUMMARY_DRUGS, TRACE_CAVEAT, RunOutputs, sample_report
from gma_core.report.html import FONT_FACES, render_html

DRUGS = (
    "RIF",
    "INH",
    "EMB",
    "PZA",
    "LFX",
    "MFX",
    "BDQ",
    "LZD",
    "CFZ",
    "CYC",
    "DLM",
    "AMK",
    "STM",
    "ETO",
    "PAS",
    "PMD",
    "RPT",
    "PTO",
    "TRD",
    "KAN",
    "CAP",
)
SUMMARY_COLS = (
    "Sample",
    "Note",
    "DR_Type",
    "QC_Status",
    "WHO_depth_QC",
    "Genome_median_depth",
    "Genome_20X_rate",
    "Mixed_infection_status",
    "Species_call",
    "Species",
    "Main_lineage",
    "Sub_lineage",
    "Q30_bases_rate_filtered",
    "Q30_reads_rate_filtered",
    "Species_ANI",
    "Lineage_markers_used",
    "Lineage_score",
    "Spoligotype",
    "Large_deletion",
    "Interpretation_mode",
)
DEPTH_NOTE = "Sample depth below 50x: minority variants (VAF 0.10) and partial deletions may be missed"


def _tsv(path, cols, rows):
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _run_folder(root):
    (root / "provenance").mkdir(parents=True)
    (root / "8_Kraken2").mkdir()
    (root / "provenance" / "run_manifest.json").write_text(
        json.dumps(
            {
                "assay": "WGS",
                "interpretation_mode": "whov3",
                "end_utc": "2026-12-01T19:02:21.156123Z",
                "engine": {
                    "wrapper": "gmawgs",
                    "wrapper_version": "2.1.0",
                    "engine_fingerprint": "ab" * 32,
                    "git_commit": "c" * 40,
                },
                "resources": {
                    "gma_rdb": {"version": "2.0.0-rc5"},
                    "gma_ldb": {"version": "2.0.0-rc2"},
                    "gma_sdb": {"version": "2.0.0-rc3"},
                },
            }
        )
    )
    base = {c: "-" for c in SUMMARY_COLS}
    s1 = {
        **base,
        "Sample": "S1",
        "Note": DEPTH_NOTE,
        "DR_Type": "pre-XDR-TB",
        "QC_Status": "PASS",
        "WHO_depth_QC": "PASS",
        "Genome_median_depth": "38",
        "Genome_20X_rate": "97.1",
        "Species_call": "Mycobacterium tuberculosis",
        "Main_lineage": "lineage2",
        "Sub_lineage": "lineage2.2.1",
        "Q30_bases_rate_filtered": "88.4",
        "Spoligotype": "000000000003771",
        "Interpretation_mode": "WHO v3",
    }
    s2 = {
        **base,
        "Sample": "S2",
        "DR_Type": "N/A",
        "QC_Status": "PASS",
        "WHO_depth_QC": "PASS",
        "Genome_median_depth": "90",
        "Species_call": "Mycobacterium avium",
        "Interpretation_mode": "WHO v3",
    }
    _tsv(root / "B.gDST_summary.tsv", SUMMARY_COLS, [s1, s2])
    calls = []
    for d in DRUGS:
        row = {
            "Sample": "S1",
            "Drug": d,
            "gDST": "S",
            "Evidence_level": "-",
            "Resistance_level": "-",
            "Mutation": "-",
            "Note": "-",
        }
        if d in ("RIF", "RPT"):
            row.update(gDST="R", Mutation="rpoB_p.Ser450Leu_99.00")
        if d in ("LFX", "MFX"):
            row.update(gDST="R", Mutation="gyrA_p.Asp94Gly_18.00", Note="Heteroresistance")
        if d in ("ETO", "PTO"):
            row.update(
                gDST="R", Mutation="ethA_deletion", Note="Partial deletion detected: ethA 4327101-4327520"
            )
        if d == "PAS":
            row.update(gDST="N/A")
        if d == "DLM":
            row.update(gDST="Not assessable (low depth)")
        calls.append(row)
        calls.append({**row, "Sample": "S2", "gDST": "N/A", "Mutation": "-", "Note": "-"})
    call_cols = ("Sample", "Drug", "gDST", "Evidence_level", "Resistance_level", "Mutation", "Note")
    _tsv(root / "B.drug_calls.tsv", call_cols, calls)
    vcols = ("Sample", "Variant", "Drug", "WHO_group", "Depth", "VAF", "NC_Change")
    _tsv(
        root / "B.variants.tsv",
        vcols,
        [
            {
                "Sample": "S1",
                "Variant": "rpoB_p.Ser450Leu",
                "Drug": "RIF;RPT",
                "WHO_group": "1;1",
                "Depth": "41",
                "VAF": "99.00",
                "NC_Change": "c.1349C>T",
            },
            {
                "Sample": "S1",
                "Variant": "gyrA_p.Asp94Gly",
                "Drug": "LFX;MFX",
                "WHO_group": "1;1",
                "Depth": "39",
                "VAF": "18.00",
                "NC_Change": "c.281A>G",
            },
            {
                "Sample": "S1",
                "Variant": "ethA_deletion",
                "Drug": "ETO;PTO",
                "WHO_group": "2;2",
                "Depth": "-",
                "VAF": "-",
                "NC_Change": "4327101-4327520",
            },
        ],
    )
    for s, gate in (("S1", "MTBC_DETECTED"), ("S2", "MTBC_NOT_DETECTED")):
        (root / "8_Kraken2" / f"{s}.species_call.tsv").write_text(
            "field\tvalue\nmtbc_gate\t" + gate + "\nmtbc_reads\t1204330\nmtbc_fraction\t0.97\n"
            "mtbc_min_reads\t14473\nmtbc_cutoff\t0.1\n"
        )
    return root


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return RunOutputs.load(_run_folder(tmp_path_factory.mktemp("report") / "out"))


def test_html_self_contained_and_deterministic(run):
    a = render_html(sample_report(run, "S1", generated="", report_version="t"))
    b = render_html(sample_report(run, "S1", generated="", report_version="t"))
    assert a == b
    assert a.count("@font-face") == len(FONT_FACES)
    assert not re.search(r"(?:src|href)=[\"'](?!data:)", a)
    assert "http://" not in a and "https://" not in a
    assert '<meta name="dcterms.created" content="2026-12-01T19:02:21Z">' in a
    assert '<div class="meta">Analysis completed 2026-12-01 19:02 UTC</div>' in a


def test_html_wgs_content(run):
    page = render_html(sample_report(run, "S1", generated="", report_version="t"), embed_fonts=False)
    circles = re.findall(r'<span class="c (R|S|U|NA)" title="(\w+):', page)
    assert [c for _, c in circles] == list(SUMMARY_DRUGS)
    states = dict((c, s) for s, c in circles)
    assert states["RIF"] == "R" and states["ETO"] == "R" and states["DLM"] == "NA" and states["CYC"] == "S"
    assert "Heteroresistance (VAF 0.18, 7 alt reads)" in page
    assert "ethA_deletion · 4327101–4327520" in page and "2 (LoF)" in page
    assert "Partial deletion detected: ethA 4327101-4327520" in page
    assert f'<div class="banner">{DEPTH_NOTE}</div>' in page
    assert "PASS (MTBC reads ≥ 14,473 and fraction ≥ 0.10)" in page
    assert "Inferred from RIF (WHO catalogue v3, Table 1)" in page


def test_report_command(run, tmp_path, capsys):
    from gmahyb.cli import main as hyb_main
    from gmawgs.cli import main as wgs_main

    dest = tmp_path / "reports"
    assert (
        wgs_main(["report", "--outdir", str(run.outdir), "--report-dir", str(dest), "--format", "html"]) == 0
    )
    assert sorted(p.name for p in dest.iterdir()) == ["S1.report.html", "S2.report.html"]
    assert (
        wgs_main(
            [
                "report",
                "--outdir",
                str(run.outdir),
                "--sample",
                "S9",
                "--report-dir",
                str(dest),
                "--format",
                "html",
            ]
        )
        != 0
    )
    assert (
        hyb_main(["report", "--outdir", str(run.outdir), "--report-dir", str(dest), "--format", "html"]) != 0
    )
    assert "use gmawgs report" in capsys.readouterr().err


def test_html_not_mtbc(run):
    page = render_html(sample_report(run, "S2", generated="", report_version="t"), embed_fonts=False)
    assert "Genotypic drug susceptibility summary" not in page
    assert "TB drug resistance is not reported" in page


# ---------------------------------------------------------------- Hyb sections (layout spec 10)
HYB_COLS = (
    *SUMMARY_COLS,
    "Species_category",
    "Species_level",
    "Species_level_score",
    "Target_median_depth",
    "Target_20X_rate",
    "On_Target_Rate",
)
TRACE_NOTE = (
    "MTBC trace (possible contamination, MTBC-specific fragment ratio 0.2900, loci 6, NTM rank 1), no DR call"
)
MASS = "Mycobacterium abscessus subsp. massiliense"


def _hyb_folder(root):
    (root / "provenance").mkdir(parents=True)
    for d in ("8_Kraken2", "11_Species", "12_Coinfection"):
        (root / d).mkdir()
    (root / "provenance" / "run_manifest.json").write_text(
        json.dumps(
            {
                "assay": "Hyb",
                "interpretation_mode": "whov3",
                "end_utc": "2026-12-01T19:04:25.802262Z",
                "engine": {
                    "wrapper": "gmahyb",
                    "wrapper_version": "2.2.0.dev0",
                    "engine_fingerprint": "cd" * 32,
                },
                "resources": {"gma_sdb": {"version": "2.0.0-rc3"}},
            }
        )
    )
    base = {c: "-" for c in HYB_COLS}
    h1 = {
        **base,
        "Sample": "H1",
        "Note": TRACE_NOTE,
        "DR_Type": "N/A",
        "QC_Status": "PASS",
        "Species_call": MASS,
        "Species_category": "A",
        "Species_level": "subspecies",
        "Mixed_infection_status": "MTBC_trace",
        "Target_median_depth": "412",
        "Interpretation_mode": "WHO v3",
    }
    h2 = {
        **base,
        "Sample": "H2",
        "DR_Type": "RR-TB",
        "QC_Status": "PASS",
        "Species_call": "Mycobacterium tuberculosis complex",
        "Species_category": "E",
        "Main_lineage": "lineage4",
        "Target_median_depth": "350",
        "Interpretation_mode": "WHO v3",
    }
    _tsv(root / "B.gDST_summary.tsv", HYB_COLS, [h1, h2])
    call_cols = ("Sample", "Drug", "gDST", "Evidence_level", "Resistance_level", "Mutation", "Note")
    calls = []
    for d in DRUGS:
        calls.append(
            {
                "Sample": "H1",
                "Drug": d,
                "gDST": "N/A",
                "Evidence_level": "-",
                "Resistance_level": "-",
                "Mutation": "-",
                "Note": "-",
            }
        )
        r = d in ("RIF", "RPT")
        calls.append(
            {
                "Sample": "H2",
                "Drug": d,
                "gDST": "R" if r else "S",
                "Evidence_level": "-",
                "Resistance_level": "-",
                "Mutation": "rpoB_p.Ser450Leu_98.00" if r else "-",
                "Note": "-",
            }
        )
    _tsv(root / "B.drug_calls.tsv", call_cols, calls)
    _tsv(
        root / "B.variants.tsv",
        ("Sample", "Variant", "Drug", "WHO_group", "Depth", "VAF", "NC_Change"),
        [
            {
                "Sample": "H2",
                "Variant": "rpoB_p.Ser450Leu",
                "Drug": "RIF;RPT",
                "WHO_group": "1;1",
                "Depth": "300",
                "VAF": "98.00",
                "NC_Change": "c.1349C>T",
            }
        ],
    )
    (root / "8_Kraken2" / "H1.species_call.tsv").write_text(
        "field\tvalue\nmtbc_gate\tMTBC_NOT_DETECTED\nmtbc_fraction\t0.04\nmtbc_cutoff\t0.1\n"
        "coinfection_status\tcompetitive_candidate\n"
    )
    (root / "8_Kraken2" / "H2.species_call.tsv").write_text(
        "field\tvalue\nmtbc_gate\tMTBC_DETECTED\nmtbc_fraction\t0.99\nmtbc_cutoff\t0.1\nmtbc_reads\t5029\n"
        "mtbc_min_reads\t144.6\n"
    )
    panel = ";".join(f"Mycobacterium sp{i}|GCF_{i}|{'a' * 64}" for i in range(30))
    (root / "12_Coinfection" / "H1.coinfection.tsv").write_text(
        "field\tvalue\n"
        + "".join(
            f"{k}\t{v}\n"
            for k, v in (
                ("coinfection_tier", "MTBC_trace"),
                ("mtbc_ratio", "0.29"),
                ("tier_loci", "6"),
                ("trace_min_ratio", "0.2125"),
                ("mixed_min_ratio", "0.6"),
                ("tier_min_loci", "3"),
                ("panel", panel),
            )
        )
    )
    lv = (
        "level",
        "candidate",
        "loci",
        "assessed",
        "support_ratio",
        "margin",
        "depth",
        "reads",
        "criteria",
        "met",
        "final",
    )
    _tsv(
        root / "11_Species" / "H1.species_levels.tsv",
        lv,
        [
            dict(
                zip(
                    lv,
                    (
                        "group",
                        "Mycobacterium abscessus complex",
                        "3",
                        "3",
                        "1.000",
                        "0.400",
                        "800",
                        "0.950",
                        "loci>=1",
                        "yes",
                        "no",
                    ),
                    strict=True,
                )
            ),
            dict(
                zip(
                    lv,
                    (
                        "species",
                        "Mycobacterium abscessus",
                        "3",
                        "3",
                        "1.000",
                        "0.400",
                        "800",
                        "0.950",
                        "support_ratio>=0.5",
                        "yes",
                        "no",
                    ),
                    strict=True,
                )
            ),
            dict(
                zip(
                    lv,
                    ("subspecies", MASS, "1", "3", "0.333", "0.800", "800", "0.900", "as v2.0", "yes", "yes"),
                    strict=True,
                )
            ),
        ],
    )
    loci = (
        "locus",
        "role",
        "read_pairs",
        "top_species",
        "top_identity",
        "second_species",
        "second_identity",
        "separation",
        "result",
        "taxa",
        "reason",
    )
    _tsv(
        root / "11_Species" / "H1.loci.tsv",
        loci,
        [
            dict(
                zip(
                    loci,
                    (
                        "rpoB",
                        "primary",
                        "900",
                        "Mycobacterium abscessus",
                        "99.800",
                        "x",
                        "97.900",
                        "1.900",
                        "species",
                        "Mycobacterium abscessus",
                        "-",
                    ),
                    strict=True,
                )
            ),
            dict(
                zip(
                    loci,
                    ("ITS", "primary", "800", MASS, "99.700", "x", "98.900", "0.800", "species", MASS, "-"),
                    strict=True,
                )
            ),
            dict(
                zip(
                    loci,
                    (
                        "rrs",
                        "secondary",
                        "50",
                        "-",
                        "-",
                        "-",
                        "-",
                        "-",
                        "not_assessable",
                        "-",
                        "aligned length ratio below 0.9",
                    ),
                    strict=True,
                )
            ),
        ],
    )
    return root


@pytest.fixture(scope="module")
def hyb(tmp_path_factory):
    return RunOutputs.load(_hyb_folder(tmp_path_factory.mktemp("hyb") / "out"))


def test_html_hyb_ntm_with_mtbc_trace(hyb):
    page = render_html(sample_report(hyb, "H1", generated="", report_version="t"), embed_fonts=False)
    heads = re.findall(r"<h2>(\d+)\. ([^<]+)</h2>", page)
    assert [t for _, t in heads] == [
        "Identification by level",
        "MTBC signal and co-infection",
        "Drug resistance",
        "Sample QC",
        "Species and lineage",
        "Method, versions and limitations",
    ]
    assert [int(n) for n, _ in heads] == [1, 2, 3, 4, 5, 6]
    assert "Genotypic drug susceptibility summary" not in page
    cards = re.findall(
        r'<div class="h"><span>(\w+)</span><span>([\w ]+)</span></div><div class="n">([^<]+)<', page
    )
    assert cards == [
        ("Group", "Met", "Mycobacterium abscessus complex"),
        ("Species", "Met", "Mycobacterium abscessus"),
        ("Subspecies", "Reported", MASS),
    ]
    assert "Support ratio 3 / 3 = 1.00 · margin 0.40 · criterion support ratio ≥ 0.5" in page
    assert "Supporting loci 3 / 3 assessed" in page and "criterion loci ≥ 1" in page
    assert '<td class="mono">rpoB</td><td>Mycobacterium abscessus</td><td class="mono">99.80%</td>' in page
    assert "not assessable (aligned length ratio below 0.9)" in page and "(secondary)" in page
    assert '<div class="on"><b>Trace ← this sample</b>0.2125 ≤ r &lt; 0.60' in page
    assert 'MTBC-specific fragment ratio (r)</td><td class="mono">0.2900' in page
    assert "0.04 (below the MTBC detection cutoff 0.10)" in page and "H37Rv + 30 NTM species" in page
    assert f"{TRACE_NOTE}. {TRACE_CAVEAT}" in page
    assert "the MTBC component is at trace level. Resistance interpretation for NTM" in page
    assert "erm(41) is not covered by the panel" in page
    assert '<div class="k">MTBC signal</div><div class="v">Trace</div>' in page


def test_html_hyb_mtbc_with_drug_calls(hyb):
    page = render_html(sample_report(hyb, "H2", generated="", report_version="t"), embed_fonts=False)
    heads = [t for _, t in re.findall(r"<h2>(\d+)\. ([^<]+)</h2>", page)]
    assert heads[:4] == [
        "Identification by level",
        "MTBC signal and co-infection",
        "Drug resistance (WHO catalogue v3)",
        "Read evidence for resistance variants",
    ]
    assert "Genotypic drug susceptibility summary" in page and "MTBC detected" in page
    assert "MTBC call: the identification levels are for non-tuberculous mycobacteria." in page
    assert 'class="strip"' not in page  # no H1 tier for an MTBC sample


def test_wgs_numbering_unchanged(run):
    page = render_html(sample_report(run, "S1", generated="", report_version="t"), embed_fonts=False)
    assert re.findall(r"<h2>(\d+)\. ", page) == ["1", "2", "3", "4", "5"]


# ---------------------------------------------------------------- Amp section (layout spec 1)
def _amp_folder(root):
    (root / "provenance").mkdir(parents=True)
    (root / "5_QC").mkdir()
    (root / "8_Kraken2").mkdir()
    (root / "provenance" / "run_manifest.json").write_text(
        json.dumps(
            {
                "assay": "Amp",
                "interpretation_mode": "whov3",
                "end_utc": "2026-12-01T19:07:04.763655Z",
                "engine": {
                    "wrapper": "gmaamp",
                    "wrapper_version": "2.2.0.dev0",
                    "engine_fingerprint": "ef" * 32,
                },
            }
        )
    )
    cols = (*SUMMARY_COLS, "Target_median_depth", "Target_20X_rate", "On_Target_Rate", "Amplicon_pass_rate")
    a1 = {c: "-" for c in cols}
    a1.update(
        Sample="A1",
        DR_Type="RR-TB",
        QC_Status="PASS",
        Species_call="Mycobacterium tuberculosis",
        Target_median_depth="1130",
        Target_20X_rate="96.40",
        Interpretation_mode="WHO v3",
    )
    _tsv(root / "B.gDST_summary.tsv", cols, [a1])
    calls = []
    for d in DRUGS:
        row = {
            "Sample": "A1",
            "Drug": d,
            "gDST": "S",
            "Evidence_level": "-",
            "Resistance_level": "-",
            "Mutation": "-",
            "Note": "-",
        }
        if d == "INH":
            row.update(
                gDST="Not assessable (low depth)", Note="Amplicon dropout: katG, deletion not excluded"
            )
        if d == "RIF":
            row.update(gDST="R", Mutation="rpoB_p.Ser450Leu_99.00")
        calls.append(row)
    _tsv(
        root / "B.drug_calls.tsv",
        ("Sample", "Drug", "gDST", "Evidence_level", "Resistance_level", "Mutation", "Note"),
        calls,
    )
    _tsv(
        root / "B.variants.tsv",
        ("Sample", "Variant", "Drug", "WHO_group", "Depth", "VAF", "NC_Change", "Note"),
        [
            {
                "Sample": "A1",
                "Variant": "rpoB_p.Ser450Leu",
                "Drug": "RIF",
                "WHO_group": "1",
                "Depth": "900",
                "VAF": "99.00",
                "NC_Change": "c.1349C>T",
                "Note": "-",
            },
            {
                "Sample": "A1",
                "Variant": "katG_p.Gly1Ala",
                "Drug": "INH",
                "WHO_group": "3",
                "Depth": "40",
                "VAF": "30.00",
                "NC_Change": "c.2G>C",
                "Note": "Near amplicon dropout: possible junction artefact",
            },
        ],
    )
    (root / "5_QC" / "A1.amplicon_depth.tsv").write_text(
        "amplicon\tstart\tend\tmedian_depth\n"
        + "".join(
            f"amp{i}\t{100 * i}\t{100 * i + 300}\t{d}\n"
            for i, d in enumerate((2739.5, 2761, 0, 12, 950, 1400))
        )
    )
    (root / "5_QC" / "A1.sample_depth.tsv").write_text(
        "field\tvalue\nmedian_depth\t1130\nge20x_rate\t96.40\namplicons\t6\namplicon_min_median_depth\t0\n"
        "amplicons_at_or_above\t-\namplicon_pass_rate\t-\n"
    )
    (root / "8_Kraken2" / "A1.species_call.tsv").write_text(
        "field\tvalue\nmtbc_gate\tMTBC_DETECTED\nmtbc_fraction\t0.99\nmtbc_cutoff\t0.1\n"
    )
    return root


def test_html_amp_amplicon_qc(tmp_path):
    run = RunOutputs.load(_amp_folder(tmp_path / "out"))
    page = render_html(sample_report(run, "A1", generated="", report_version="t"), embed_fonts=False)
    heads = [t for _, t in re.findall(r"<h2>(\d+)\. ([^<]+)</h2>", page)]
    assert heads == [
        "Drug resistance (WHO catalogue v3)",
        "Read evidence for resistance variants",
        "Sample QC",
        "Species and lineage",
        "Amplicon QC",
        "Method, versions and limitations",
    ]
    assert "Spoligotype" not in page  # Amp: no spoligotype (layout spec 1)
    assert "Amplicon: large deletions are not called" in page and page.count("Amplicon pass rate") == 1
    assert "<td>Amplicons</td><td>6</td>" in page and "<td>Amplicons below 20×</td><td>2</td>" in page
    assert "Median of amplicon median depths</td><td>1,175×" in page
    assert "Not set (no amplicon depth minimum in this run)" in page
    assert "<td>Dropout genes (deletion not excluded)</td><td>katG</td>" in page
    assert "possible junction artefact)</td><td>1</td>" in page
    assert re.findall(r'<td class="mono">(amp\d)</td>', page)[:2] == ["amp2", "amp3"]  # lowest first


def _pdf_text(pdf: bytes) -> bytes:
    """The PDF bytes with every FlateDecode stream decompressed (object streams hold the info and fonts)."""
    import zlib

    parts = [pdf]
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", pdf, re.S):
        try:
            parts.append(zlib.decompress(m.group(1)))
        except zlib.error:
            continue
    return b"\n".join(parts)


def test_pdf_report_deterministic_and_isolated(run, tmp_path):
    """report --format both: the PDF has the run end as its dates, a fixed identifier, only the package fonts
    (Liberation), embedded fonts that apply (the font CSS is not escaped), and the same bytes when made again
    (report.pdf)."""
    pytest.importorskip("weasyprint")
    import os

    from gmawgs.cli import main as wgs_main

    a, b = tmp_path / "a", tmp_path / "b"
    for d in (a, b):
        assert (
            wgs_main(["report", "--outdir", str(run.outdir), "--sample", "S1", "--report-dir", str(d)]) == 0
        )
    assert sorted(p.name for p in a.iterdir()) == ["S1.report.html", "S1.report.pdf"]
    pdf = (a / "S1.report.pdf").read_bytes()
    assert pdf == (b / "S1.report.pdf").read_bytes()
    text = _pdf_text(pdf)
    assert pdf.startswith(b"%PDF-") and b"D:20261201190221" in text
    fonts = {name for _, name in re.findall(rb"/BaseFont\s*/([A-Z]{6}\+)?([A-Za-z-]+)", text)}
    # the embedded web fonts (GMA Sans / GMA Mono = Liberation subsets) and the Liberation fallback of the
    # package font folder only (FONTCONFIG_FILE isolation); no system font
    assert fonts and all(name.startswith((b"GMA-", b"Liberation")) for name in fonts), fonts
    assert b"Liberation Sans" in text and b"DejaVu" not in text
    html = (a / "S1.report.html").read_text()
    assert "font-family:'GMA Sans'" in html and "&#39;GMA" not in html  # @font-face rules that apply
    assert "gma_report_fonts_" not in os.environ.get("FONTCONFIG_FILE", "")
