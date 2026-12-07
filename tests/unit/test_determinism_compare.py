"""scripts/determinism_compare.py (v2.1 determinism check): rules, judgement files byte-identical, PASS /
FAIL. Synthetic folders only."""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "determinism_compare.py"


def load():
    spec = importlib.util.spec_from_file_location("determinism_compare", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def write(root: Path, files: dict[str, str]) -> None:
    for rel, text in files.items():
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)


def test_rules() -> None:
    dc = load()
    assert dc.rule("provenance/run_manifest.json") == "N0"
    assert dc.rule("chunks/c01/evidence/logs/S1/x.log") == "N0"  # any depth (batch-run chunks)
    assert dc.rule("chunks/c01/interpret/provenance/timing.tsv") == "N0"
    assert dc.rule("5_QC/S1_dup_removed.whole.stats") == "N5"
    assert dc.rule("12_Coinfection/S1.mtbc_only.bam") == "N1"
    assert dc.rule("6_Variant_Call/S1.normalized.vcf") == "N4"
    assert dc.rule("T.gDST_summary.tsv") == "N11"
    assert dc.is_judgement("T.gDST_summary.tsv") and dc.is_judgement("10_Judgement/S1.drug_calls.tsv")
    assert not dc.is_judgement("chunks/c01/T.gDST_summary.tsv") and not dc.is_judgement("5_QC/S1.stats")


def test_compare(tmp_path: Path) -> None:
    dc = load()
    base = {"case1/T.drug_calls.tsv": "a\n", "case1/5_QC/S1.whole.stats": "# cmd 1\nSN\t1\n",
            "case1/provenance/run_manifest.json": "{\"t\": 1}\n", "case1/logs/S1/x.log": "1\n"}
    write(tmp_path / "A", base)
    # B: run-dependent lines only (stats comment, manifest, log): PASS
    write(tmp_path / "B", {**base, "case1/5_QC/S1.whole.stats": "# cmd 2\nSN\t1\n",
                           "case1/provenance/run_manifest.json": "{\"t\": 2}\n",
                           "case1/logs/S1/x.log": "2\n"})
    assert dc.main([str(tmp_path / "o1"), f"A={tmp_path / 'A'}", f"B={tmp_path / 'B'}"]) == 0
    assert (tmp_path / "o1" / "GATE_SUMMARY.txt").read_text().startswith("DETERMINISM=PASS")
    rows = (tmp_path / "o1" / "COMPARE.tsv").read_text().splitlines()
    assert any(r.endswith("\tSAME_AFTER_N5") for r in rows) and len(rows) == 3  # manifest and log excluded
    # C: a judgement file differs, and a file is missing: FAIL
    write(tmp_path / "C", {"case1/T.drug_calls.tsv": "b\n", "case1/provenance/run_manifest.json": "{}\n"})
    assert dc.main([str(tmp_path / "o2"), f"A={tmp_path / 'A'}", f"C={tmp_path / 'C'}"]) == 1
    summary = (tmp_path / "o2" / "SUMMARY.tsv").read_text().splitlines()[1].split("\t")
    assert summary[-3:] == ["1", "1", "FAIL"]  # differ 1, missing 1


def test_n12_batch_sheet_and_chunk_logs(tmp_path: Path) -> None:
    """Procedure 3 (PI 11-30 pm 5): N12a chunk console logs excluded; N12b EVIDENCE_SHEET.tsv compared
    after the
    case output folder path is replaced; everything else as before."""
    dc = load()
    assert dc.rule("chunks/c01/log_evidence.txt") == "N12a"
    assert dc.rule("chunks/c12/log_interpret.txt") == "N12a"
    assert dc.rule("chunks/c01/notes.txt") == "N11" and dc.rule("log_x.txt") == "N11"
    assert dc.rule("evidence/EVIDENCE_SHEET.tsv") == "N12b"
    for run in ("A", "B"):
        case = tmp_path / run / "wgs_batch"
        write(tmp_path / run, {
            "wgs_batch/evidence/EVIDENCE_SHEET.tsv":
                f"sample_id\tevidence\taliases\nS1\t{case}/evidence/S1.tar.gz\t\n",
            "wgs_batch/chunks/c01/log_evidence.txt": f"{run} 12:00 started\n",
            "wgs_batch/T.drug_calls.tsv": "a\n"})
    assert dc.main([str(tmp_path / "o"), f"A={tmp_path / 'A'}", f"B={tmp_path / 'B'}"]) == 0
    rows = (tmp_path / "o" / "COMPARE.tsv").read_text().splitlines()[1:]
    assert sorted(r.split("\t")[2:] for r in rows) == [
        ["T.drug_calls.tsv", "N11", "yes", "SAME"],
        ["evidence/EVIDENCE_SHEET.tsv", "N12b", "no", "SAME_AFTER_N12b"]]
    # another archive name in the sheet still differs
    sheet = tmp_path / "B" / "wgs_batch" / "evidence" / "EVIDENCE_SHEET.tsv"
    sheet.write_text(sheet.read_text().replace("S1.tar.gz", "S2.tar.gz"))
    assert dc.main([str(tmp_path / "o2"), f"A={tmp_path / 'A'}", f"B={tmp_path / 'B'}"]) == 1
