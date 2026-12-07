"""Batch mode end to end on synthetic v1 folders (§92 D1, D4, D5, D8, D9; dry run). Synthetic IDs only."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path

import pytest
from conftest import QC_MTBC, make_v1_sample, pin_threads, require_command, write_v1_bam

pytestmark = pytest.mark.resources


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(cmd: list[str], resources: Path) -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "GMA_V2_RESOURCES": str(resources)}
    return subprocess.run(pin_threads(cmd), capture_output=True, text=True, env=env, check=False)


@pytest.fixture
def setup(resources_dir: Path, tmp_path: Path):
    v1 = tmp_path / "v1"
    ref = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(
        v1,
        "MTB1",
        [("Mycobacterium tuberculosis", 1773, 90000, 0.9), ("Mycobacterium avium", 1764, 10000, 0.1)],
        qc=QC_MTBC,
    )
    write_v1_bam(out, "MTB1", ref, snvs={761110: "T"})
    out2 = make_v1_sample(v1, "MTB2", [("Mycobacterium tuberculosis", 1773, 99000, 0.99)], qc=QC_MTBC)
    write_v1_bam(out2, "MTB2", ref)
    make_v1_sample(v1, "NTM1", [("Mycobacteroides abscessus", 36809, 990, 0.99)])
    make_v1_sample(v1, "NOBR1", None, kreport=True)  # Kraken2 report only, Bracken failed
    samples = ["MTB1", "MTB2", "NOBR1", "NTM1"]
    sheet = tmp_path / "batch.tsv"
    sheet.write_text(
        "sample_id\tv1_output_dir\taliases\n" + "".join(f"{s}\t{v1 / s / 'output'}\t\n" for s in samples)
    )
    ex = tmp_path / "excl"
    ex.mkdir()
    (ex / "IDS_A.tsv").write_text("id\tid_type\tset\nSYN-EXCL-1\tbiosample\tA\n")
    (ex / "IDS_B.tsv").write_text("id_type\tvalue\nsra_run\tSYN-EXCL-2\nbioproject\tSYN-PRJ-1\n")
    (ex / "HOLD_LIST.tsv").write_text("set\tstrain_or_label\treason\nA\tSYN-X\tcorrespondence\n")
    (ex / "SHA256SUMS").write_text(
        "".join(f"{_sha(ex / f)}  {f}\n" for f in ("IDS_A.tsv", "IDS_B.tsv", "HOLD_LIST.tsv"))
    )
    version = _sha(ex / "SHA256SUMS")
    hold = tmp_path / "engine_sheet_v1dir_hold.tsv"
    hold.write_text("sample_id\tv1_output_dir\nSYN-HOLD-1\t/nonexistent/hold1\n")
    up = tmp_path / "upstream.tsv"
    up.write_text(
        "sample_id\tupstream_server\tupstream_samtools_version\tupstream_source\n"
        + "".join(f"{s}\tKappa\t1.23\tbatch_rule_estimate:batch_script_node\n" for s in samples)
        + "OTHER-1\tIota\t1.22.1\tbam_header_observed\n"
    )
    common = [
        "--exclusion-dir",
        str(ex),
        "--exclusion-list-version",
        version,
        "--hold-sheet",
        str(hold),
        "--hold-sheet-sha256",
        _sha(hold),
        "--batch",
        "T",
        "--jobs",
        "1",
        "--threads",
        "1",
    ]
    upargs = ["--upstream-sheet", str(up), "--upstream-sheet-sha256", _sha(up)]
    return {
        "tmp": tmp_path,
        "sheet": sheet,
        "common": common,
        "up": upargs,
        "samples": samples,
        "ex": ex,
        "hold": hold,
        "upfile": up,
    }


def test_dry_run_and_refusals(setup, resources_dir: Path) -> None:
    exe = require_command("gmawgs")
    s = setup
    cp = run(
        [exe, "batch-evidence", "--dry-run", "--samplesheet", str(s["sheet"]), *s["common"], *s["up"]],
        resources_dir,
    )
    assert cp.returncode == 0, cp.stderr
    rep = json.loads(cp.stdout)
    assert rep["result"] == "PASS" and rep["samplesheet"]["rows"] == 4 and rep["exclusion_list"]["ids"] == 3
    assert rep["paths"]["v1_output_dir"] == {"present": 4, "missing": 0}
    assert rep["upstream_sheet"]["joined"] == 4 and rep["upstream_sheet"]["rows"] == 5
    assert not (s["tmp"] / "out").exists()
    # the hold sheet itself is refused
    cp = run(
        [exe, "batch-evidence", "--dry-run", "--samplesheet", str(s["hold"]), *s["common"]], resources_dir
    )
    assert cp.returncode != 0 and "hold sheets are not accepted" in cp.stderr
    # wrong list version, an excluded value-column ID, a sample missing from the upstream sheet
    bad = [a if a != s["common"][3] else "0" * 64 for a in s["common"]]
    cp = run([exe, "batch-evidence", "--dry-run", "--samplesheet", str(s["sheet"]), *bad], resources_dir)
    assert cp.returncode != 0 and "differs from --exclusion-list-version" in cp.stderr
    ex_sheet = s["tmp"] / "batch_ex.tsv"
    lines = s["sheet"].read_text().splitlines()
    lines[2] = lines[2] + "SYN-excl-2"  # MTB2 with an alias on the list (value column, case ignored)
    ex_sheet.write_text("\n".join(lines) + "\n")
    cp = run(
        [exe, "batch-evidence", "--dry-run", "--samplesheet", str(ex_sheet), *s["common"]], resources_dir
    )
    assert cp.returncode != 0 and "on the exclusion list" in cp.stderr and "SYN-EXCL" not in cp.stderr
    up2 = s["tmp"] / "upstream_short.tsv"
    up2.write_text("".join(s["upfile"].read_text().splitlines(keepends=True)[:3]))
    cp = run(
        [
            exe,
            "batch-evidence",
            "--dry-run",
            "--samplesheet",
            str(s["sheet"]),
            *s["common"],
            "--upstream-sheet",
            str(up2),
            "--upstream-sheet-sha256",
            _sha(up2),
        ],
        resources_dir,
    )
    assert cp.returncode != 0 and "not in the upstream sheet" in cp.stderr


def test_kraken2_failure_samples_dry_run_and_evidence(setup, resources_dir: Path) -> None:
    """Spec 1.2 / 10.1 (TB-GPDB note 040): a v1 folder with neither <s>.S.braken nor <s>.kreport (Kraken2
    failed for the whole v1 batch) fails the input check (v1_inputs) of batch-evidence: exit code 7, no batch
    output. A folder with the Kraken2 report only (v1 Bracken failed) passes v1_inputs (gate not evaluated).
    PI sync 19 supplement 3: only that sample fails; the other samples are processed to the end, but the batch
    tables are not made (batch-evidence exit 7; batch-run exit 1 after every chunk ran, nothing merged).
    v2.1 L20 (PI 11-29): the dry run lists 8_Kraken2/ and 3_fastqc/ of each v1 folder and catches the sample
    (result FAIL, exit code 3); --dry-run-out writes the failed rows and a sheet of the other rows, which
    runs."""
    exe = require_command("gmawgs")
    s = setup
    v1 = s["tmp"] / "v1"
    make_v1_sample(v1, "NOKR1", None)  # neither S.braken nor kreport
    assert not list((v1 / "NOKR1" / "output").glob("8_Kraken2/*"))
    sheet = s["tmp"] / "batch_kraken2_failure.tsv"
    sheet.write_text(
        "sample_id\tv1_output_dir\taliases\n"
        + "".join(f"{a}\t{v1 / a / 'output'}\t\n" for a in ("MTB2", "NOBR1", "NOKR1"))
    )
    dro = s["tmp"] / "dry_run_kraken2_failure"
    cp = run([exe, "batch-evidence", "--dry-run", "--dry-run-out", str(dro), "--samplesheet", str(sheet),
              *s["common"]], resources_dir)
    assert cp.returncode == 3, cp.stderr
    rep = json.loads(cp.stdout)
    assert rep["dry_run"] == "gma.batch_dry_run.v2" and rep["result"] == "FAIL"
    assert rep["fail_reasons"] == ["missing_v1_inputs"] and rep["rows_failed"] == 1
    assert rep["paths"]["v1_output_dir"] == {"present": 3, "missing": 0}
    assert rep["v1_inputs"] == {"checked": 3, "kraken2_missing": 1, "fastqc_missing": 0, "rows_missing": 1}
    assert "NOKR1" not in cp.stdout
    assert (dro / "failed_reasons.tsv").read_text() == "sample_id\treasons\nNOKR1\tkraken2\n"
    assert (dro / "failed_rows.tsv").read_text().splitlines()[1].startswith("NOKR1\t")
    passed = dro / "passed_rows.tsv"
    assert [x.split("\t")[0] for x in passed.read_text().splitlines()] == ["sample_id", "MTB2", "NOBR1"]
    cp = run([exe, "batch-evidence", "--dry-run", "--samplesheet", str(passed), *s["common"]], resources_dir)
    assert cp.returncode == 0 and json.loads(cp.stdout)["result"] == "PASS", cp.stderr
    out = s["tmp"] / "ev_kraken2_failure"
    cmd = [exe, "batch-evidence", "--samplesheet", str(sheet), "--outdir", str(out), *s["common"]]
    cp = run(cmd, resources_dir)
    assert cp.returncode == 7, cp.stderr
    assert "NOKR1: no Kraken2/Bracken output" in cp.stderr
    man = json.loads((out / "provenance" / "run_manifest.json").read_text())
    st = {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}
    assert man["status"] == "failed"
    assert st[("NOKR1", "v1_inputs")] == "failed"
    assert st[("NOBR1", "v1_inputs")] == "executed" and st[("MTB2", "v1_inputs")] == "executed"
    assert {v for (a, _), v in st.items() if a == "_batch"} == {"not_run"}
    assert not (out / "evidence" / "EVIDENCE_SHEET.tsv").exists()
    # only the failing sample stops: its later stages are not run, the other samples are processed to the end
    assert {v for (a, g), v in st.items() if a == "NOKR1" and g != "v1_inputs"} == {"not_run"}
    for a in ("MTB2", "NOBR1"):
        assert st[(a, "evidence_pack")] == "executed" and st[(a, "evidence_cleanup")] == "executed", a
        assert (out / "evidence" / f"{a}.evidence.tar.gz").is_file(), a
    # batch-run: the other chunks run evidence and interpretation; the chunk with the failing sample stops
    # after batch-evidence (exit 7, no interpretation); no merged tables; batch_run.json failed; exit code 1
    many = s["tmp"] / "run_kraken2_failure"
    cp = run([exe, "batch-run", "--samplesheet", str(sheet), "--outdir", str(many), "--chunks", "2",
              *s["common"]], resources_dir)
    assert cp.returncode == 1, cp.stderr
    br = json.loads((many / "provenance" / "batch_run.json").read_text())
    ch = {c["chunk"]: c for c in br["chunks"]}
    assert br["status"] == "failed" and br["merged_tables"] == []
    assert ch["c01"]["samples"] == 2 and ch["c01"]["evidence"] == 0 and ch["c01"]["interpret"] == 0
    assert ch["c02"]["samples"] == 1 and ch["c02"]["evidence"] == 7 and "interpret" not in ch["c02"]
    assert (many / "chunks" / "c01" / "interpret" / "T.drug_calls.tsv").is_file()
    assert not (many / "chunks" / "c02" / "interpret").exists()
    assert not list(many.glob("T.*.tsv"))
    assert "ERROR: 1 chunk(s) failed: c02 (evidence 7, interpret -)" in cp.stderr
    # PI 11-28 10:00 item 2 (manual 8, runbook 3): the same command again skips the finished samples and
    # fails again at v1_inputs; with the sample dropped from the sheet the same folder stops (batch-evidence
    # exit 4, batch-run exit 2) until --resume (batch-evidence) or --restart (batch-run) is given
    cp = run(cmd, resources_dir)
    assert cp.returncode == 7 and "NOKR1: no Kraken2/Bracken output" in cp.stderr, cp.stderr
    dropped = s["tmp"] / "batch_kraken2_failure_dropped.tsv"
    dropped.write_text("".join(sheet.read_text().splitlines(keepends=True)[:3]))
    cmd2 = [exe, "batch-evidence", "--samplesheet", str(dropped), "--outdir", str(out), *s["common"]]
    cp = run(cmd2, resources_dir)
    assert cp.returncode == 4 and "samplesheet_sha256" in cp.stderr, cp.stderr
    cp = run([*cmd2, "--resume"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    rows = (out / "evidence" / "EVIDENCE_SHEET.tsv").read_text().splitlines()[1:]
    assert [r.split("\t")[0] for r in rows] == ["MTB2", "NOBR1"]
    brun = [exe, "batch-run", "--outdir", str(many), "--chunks", "2", *s["common"]]
    cp = run([*brun, "--samplesheet", str(sheet)], resources_dir)
    assert cp.returncode == 1 and "c02 (evidence 7, interpret -)" in cp.stderr, cp.stderr
    cp = run([*brun, "--samplesheet", str(dropped)], resources_dir)
    assert cp.returncode == 2 and "differs from the chunk of this sheet" in cp.stderr, cp.stderr
    assert "use --restart" in cp.stderr  # v2.1 L20: the message names --restart
    cp = run([*brun, "--samplesheet", str(dropped), "--restart"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert json.loads((many / "provenance" / "batch_run.json").read_text())["status"] == "completed"
    assert list(many.glob("T.*.tsv")) and len(list(s["tmp"].glob("run_kraken2_failure.prev_*"))) == 1


def test_batch_run_chunks_equal_single_process(setup, resources_dir: Path) -> None:
    exe = require_command("gmawgs")
    s = setup
    one_ev, one_it = s["tmp"] / "one_ev", s["tmp"] / "one_it"
    cp = run(
        [
            exe,
            "batch-evidence",
            "--samplesheet",
            str(s["sheet"]),
            "--outdir",
            str(one_ev),
            *s["common"],
            *s["up"],
        ],
        resources_dir,
    )
    assert cp.returncode == 0, cp.stderr
    # D5: the archive was checked and the sample's run files removed (listed with size and SHA-256)
    rec = (one_ev / "provenance" / "cleanup" / "MTB1.evidence_cleanup.tsv").read_text().splitlines()
    assert rec[0] == "path\tsize\tsha256\tstatus" and len(rec) > 5
    assert not (one_ev / "12_Evidence" / "MTB1.read_evidence.tsv").exists()
    assert (one_ev / "evidence" / "MTB1.evidence.tar.gz").is_file()
    sheet1 = (one_ev / "evidence" / "EVIDENCE_SHEET.tsv").read_bytes()
    cp = run(
        [
            exe,
            "batch-evidence",
            "--samplesheet",
            str(s["sheet"]),
            "--outdir",
            str(one_ev),
            *s["common"],
            *s["up"],
            "--resume",
        ],
        resources_dir,
    )
    assert cp.returncode == 0, cp.stderr
    man = json.loads((one_ev / "provenance" / "run_manifest.json").read_text())
    assert {r["status"] for r in man["stages"] if r["sample"] != "batch"} == {"skipped"}
    assert (one_ev / "evidence" / "EVIDENCE_SHEET.tsv").read_bytes() == sheet1
    cp = run(
        [
            exe,
            "batch-interpret",
            "--samplesheet",
            str(one_ev / "evidence" / "EVIDENCE_SHEET.tsv"),
            "--outdir",
            str(one_it),
            *s["common"],
        ],
        resources_dir,
    )
    assert cp.returncode == 0, cp.stderr
    with (one_it / "T.provenance.tsv").open() as h:  # by name (v2.2 columns follow it, r6.15)
        prov_it = list(csv.DictReader(h, delimiter="\t"))
    assert prov_it and all(r["Evidence_engine_check"] == "same evidence layer" for r in prov_it)
    # v2.2 GPDB 049-1: the evidence stage settings equal this run's settings
    assert all(r["Evidence_settings_check"].startswith("same settings (") for r in prov_it), prov_it
    assert int(prov_it[0]["Evidence_settings_check"].split("(")[1].split()[0]) > 0
    ev_sheet = str(one_ev / "evidence" / "EVIDENCE_SHEET.tsv")
    # an evidence setting changed for the interpretation (qc.min_coverage_depth is a qc stage setting of the
    # evidence layer) is refused (exit 3, sheets next to the output folder); the development bypass records it
    it_set = s["tmp"] / "it_set"
    cmd_set = [exe, "batch-interpret", "--samplesheet", ev_sheet, "--outdir", str(it_set), *s["common"],
               "--set", "qc.min_coverage_depth=25"]
    cp = run(cmd_set, resources_dir)
    assert cp.returncode == 3 and "evidence settings different" in cp.stderr, cp.stderr
    reasons = (Path(f"{it_set}.evidence_check") / "failed_reasons.tsv").read_text().splitlines()
    diff = "qc: qc.min_coverage_depth evidence 30.0 vs interpretation 25.0"
    assert any(diff in r for r in reasons), reasons
    assert not it_set.exists()
    cp = run([*cmd_set, "--accept-evidence-settings-differences"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    with (it_set / "T.provenance.tsv").open() as h:
        prov_set = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert prov_set["MTB1"]["Evidence_settings_check"].startswith(
        f"settings differ, accepted (development): {diff}")
    # interpretation-only settings (the v2.2 rule keys off = v2.1.0) are not evidence settings: accepted
    from conftest import keys_off
    cp = run([exe, "batch-interpret", "--samplesheet", ev_sheet, "--outdir", str(s["tmp"] / "it_off"),
              *s["common"], *keys_off("WGS")], resources_dir)
    assert cp.returncode == 0, cp.stderr
    # PI 12-04 am 2: the development option is recorded whenever it is given (same settings too) and warned
    from gma_core.cli import ACCEPT_SETTINGS_GIVEN
    cp = run([exe, "batch-interpret", "--samplesheet", ev_sheet, "--outdir", str(s["tmp"] / "it_flag"),
              *s["common"], "--accept-evidence-settings-differences"], resources_dir)
    assert cp.returncode == 0 and "WARNING: --accept-evidence-settings-differences" in cp.stderr, cp.stderr
    with (s["tmp"] / "it_flag" / "T.provenance.tsv").open() as h:
        prov_flag = list(csv.DictReader(h, delimiter="\t"))
    assert prov_flag and all(r["Evidence_settings_check"].endswith(f"; {ACCEPT_SETTINGS_GIVEN}")
                             for r in prov_flag), prov_flag
    assert all(r["Evidence_settings_check"].startswith("same settings (") for r in prov_flag), prov_flag
    # v2.1 GPDB 045-3: an archive of another evidence layer is refused (nothing interpreted, sheets written
    # next to the output folder); the development bypass interprets it and the provenance table records it
    from gma_core.batch.evidence import pack, unpack
    from gma_core.interpret.stages import SpeciesStage
    ev_lines = (one_ev / "evidence" / "EVIDENCE_SHEET.tsv").read_text().splitlines()
    idx = ev_lines[0].split("\t").index("evidence")
    first = ev_lines[1].split("\t")
    data = unpack(Path(first[idx]))
    meta = json.loads(data["EVIDENCE.json"])
    for st in meta["stages"]:
        if st["stage"] == "species":
            st["version"] = "4"  # the species stage of v2.0
    data["EVIDENCE.json"] = (json.dumps(meta, sort_keys=True, indent=1) + "\n").encode()
    old = s["tmp"] / "old_engine.evidence.tar.gz"
    old.write_bytes(pack(data))
    first[idx] = str(old)
    sheet_old = s["tmp"] / "evidence_old.tsv"
    sheet_old.write_text("\n".join([ev_lines[0], "\t".join(first), *ev_lines[2:]]) + "\n")
    it_old = s["tmp"] / "it_old"
    cmd_old = [exe, "batch-interpret", "--samplesheet", str(sheet_old), "--outdir", str(it_old), *s["common"]]
    cp = run(cmd_old, resources_dir)
    assert cp.returncode == 3 and "another evidence engine" in cp.stderr, cp.stderr
    chk = Path(f"{it_old}.evidence_check")
    reasons = (chk / "failed_reasons.tsv").read_text().splitlines()
    assert len(reasons) == 2 and reasons[1].startswith(first[0] + "\t")
    assert f"species 4 vs {SpeciesStage.version}" in reasons[1] and "evidence engine" in reasons[1]
    assert len((chk / "passed_rows.tsv").read_text().splitlines()) == len(ev_lines) - 1
    assert not it_old.exists()
    cp = run([*cmd_old, "--accept-other-engine-evidence"], resources_dir)
    assert cp.returncode == 0 and "WARNING: --accept-other-engine-evidence" in cp.stderr, cp.stderr
    with (it_old / "T.provenance.tsv").open() as h:
        prov_old = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert prov_old[first[0]]["Evidence_engine_check"].startswith(
        "other evidence engine accepted (development): ")
    # PI 12-04 am decision 2: the development option is recorded whenever it is given (same engine rows too)
    from gma_core.cli import ACCEPT_ENGINE_GIVEN
    others = [r for sid, r in prov_old.items() if sid != first[0]]
    assert others and all(r["Evidence_engine_check"] == f"same evidence layer; {ACCEPT_ENGINE_GIVEN}"
                          for r in others), others
    # D8: two chunk processes, tables merged in sample ID order = one process
    many = s["tmp"] / "many"
    cp = run(
        [
            exe,
            "batch-run",
            "--samplesheet",
            str(s["sheet"]),
            "--outdir",
            str(many),
            "--chunks",
            "2",
            *s["common"],
            *s["up"],
        ],
        resources_dir,
    )
    assert cp.returncode == 0, cp.stderr
    br = json.loads((many / "provenance" / "batch_run.json").read_text())
    assert [c["samples"] for c in br["chunks"]] == [2, 2] and br["status"] == "completed"
    for t in (
        "T.gDST_summary.tsv",
        "T.drug_calls.tsv",
        "T.variants.tsv",
        "T.provenance.tsv",
        "T.limitations.tsv",
        "T.low_depth_assessability.tsv",
    ):
        assert (many / t).read_bytes() == (one_it / t).read_bytes(), t
    for a in s["samples"]:
        assert (
            many
            / "chunks"
            / ("c01" if a in ("MTB1", "MTB2") else "c02")
            / "evidence"
            / "evidence"
            / f"{a}.evidence.tar.gz"
        ).read_bytes() == (one_ev / "evidence" / f"{a}.evidence.tar.gz").read_bytes()
    # v2.0.1 (§97): the same batch-run in its folder continues (every chunk stage skipped, same tables);
    # --restart moves the folder aside and starts again; a folder that is not a batch-run folder is refused
    many_cmd = [exe, "batch-run", "--samplesheet", str(s["sheet"]), "--outdir", str(many), "--chunks", "2",
                *s["common"], *s["up"]]
    tables = {t: (many / t).read_bytes() for t in ("T.gDST_summary.tsv", "T.drug_calls.tsv")}
    cp = run(many_cmd, resources_dir)
    assert cp.returncode == 0, cp.stderr
    for c in ("c01", "c02"):
        for layer in ("evidence", "interpret"):
            man = json.loads((many / "chunks" / c / layer / "provenance" / "run_manifest.json").read_text())
            assert {r["status"] for r in man["stages"]} <= {"skipped", "not_applicable"}, (c, layer)
    assert all((many / t).read_bytes() == b for t, b in tables.items())
    cp = run([*many_cmd, "--restart"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    prev = [p for p in s["tmp"].iterdir() if p.name.startswith("many.prev_")]
    assert len(prev) == 1 and (prev[0] / "provenance" / "batch_run.json").is_file()
    assert all((many / t).read_bytes() == b for t, b in tables.items())
    other = s["tmp"] / "other"
    other.mkdir()
    (other / "notes.txt").write_text("x")
    cp = run([*many_cmd[:5], str(other), *many_cmd[6:]], resources_dir)
    assert cp.returncode != 0 and "not a batch-run output folder" in cp.stderr
    assert (other / "notes.txt").is_file()
    # summary: Bracken failed -> Not assessable (sample QC failed); batch species columns N/A
    rows = {r.split("\t")[0]: r.split("\t") for r in (one_it / "T.gDST_summary.tsv").read_text().splitlines()}
    head = rows["Sample"]
    nobr = dict(zip(head, rows["NOBR1"], strict=True))
    assert nobr["DR_Type"] == "N/A" and nobr["Species_call"] == "N/A"  # v2.1 E3: gate from the report
    # D4 / D9: upstream values carried by the archive; @PG of the synthetic BAM compared with the sheet value
    prov = [r.split("\t") for r in (one_it / "T.provenance.tsv").read_text().splitlines()]
    p = {r[0]: dict(zip(prov[0], r, strict=True)) for r in prov[1:]}
    assert p["MTB1"]["Upstream_server"] == "Kappa" and p["MTB1"]["Upstream_samtools_version"] == "1.23"
    assert p["MTB1"]["BAM_PG_check"] in ("match", "mismatch", "unreadable")
    assert p["NTM1"]["BAM_PG_samtools_version"] == "no BAM" and p["NTM1"]["BAM_PG_check"] == "unreadable"
    assert p["MTB1"]["Exclusion_list_version"] == s["common"][3] and p["MTB1"]["Low_depth_rule"] == "B+"
    # v2.0.1: engine commits carry '-dirty' when the work tree was not clean (evidence: tracked changes in
    # the archive; interpretation: git status of the run)
    ev_eng = json.loads((one_ev / "provenance" / "run_manifest.json").read_text())["engine"]
    it_eng = json.loads((one_it / "provenance" / "run_manifest.json").read_text())["engine"]
    assert p["MTB1"]["Evidence_engine_commit"] == ev_eng["git_commit"] + (
        "-dirty" if ev_eng["git_tracked_changes"] else "")
    assert p["MTB1"]["Interpretation_engine_commit"] == it_eng["git_commit"] + (
        "-dirty" if it_eng["git_dirty"] else "")
    # §94 A: MTBC gate per sample (v1 Bracken in the batch mode; Bracken missing: v2.1 E3 from the report)
    assert p["MTB1"]["MTBC_gate_source"] == "v1 Bracken" and float(p["MTB1"]["MTBC_fraction"]) >= 0.1
    assert p["MTB1"]["MTBC_gate_cutoff"] == "0.1"
    assert (p["NOBR1"]["MTBC_fraction"], p["NOBR1"]["MTBC_gate_source"]) == (
        "0.000000", "Kraken2 report (no Bracken output)")
