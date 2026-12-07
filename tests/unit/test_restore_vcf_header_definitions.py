"""scripts/restore_vcf_header_definitions.py: v2.0 VCF header definitions (PI sync 14 item 3); synthetic."""

from __future__ import annotations

import hashlib
import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "restore_vcf_header_definitions.py"
FIXED_HEAD = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=NC_000962.3,length=4411532>\n"
    "##source=gma-core run: synthetic\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN0001\n"
)
RECORDS = (
    "NC_000962.3\t1849\t.\tC\tA\t225.007\t.\tDP=160;VDB=0.55;SGB=-0.69;MQSBZ=0;MQ0F=0;AF1=1;AC1=1;"
    "DP4=0,0,70,43;MQ=60;FQ=-99\tGT:PL:AD\t1/1:255,255,0:0,113\n"
    "NC_000962.3\t7582\t.\tAG\tA\t30.0004\t.\tINDEL;IDV=9;IMF=0.2;DP=134;VDB=0.38;SGB=-0.69;RPBZ=0.75;MQBZ=0;"
    "MQSBZ=0;BQBZ=1.14;SCBZ=0.51;MQ0F=0;AF1=0.5;AC1=1;DP4=40,40,20,20;MQ=60;FQ=30;PV4=1,1,1,1\t"
    "GT:PL:AD\t0/1:60,0,60:80,40\n"
)


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location("restore_vcf_header_definitions", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def run_folder(tmp_path: Path) -> Path:
    run = tmp_path / "run"
    for rel in (
        "6_Variant_Call/SYN0001_filtered.vcf",
        "6_Variant_Call/SYN0001.recall_nodp.vcf",
        "chunks/c01/interpret/6_Variant_Call/SYN0002.recall_v1filters.vcf",
    ):
        (run / rel).parent.mkdir(parents=True, exist_ok=True)
        (run / rel).write_text(FIXED_HEAD + RECORDS)
    (run / "10_Judgement").mkdir()
    (run / "10_Judgement" / "SYN0001.variants.tsv").write_text("x\n")
    return run


def test_definition_file_covers_the_calling_block(tool) -> None:
    defs = tool.read_definitions(tool.DEFINITIONS)
    keys = [k for k, _ in defs]
    assert len(defs) == 26 and len(set(keys)) == 26
    assert {k for k, i in keys} == {"FILTER", "ALT", "INFO", "FORMAT"}
    assert {i for k, i in keys if k == "FORMAT"} == {"GT", "PL", "AD"}
    assert tool.used_keys(RECORDS.encode()) <= set(keys)


def test_definitions_added_records_byte_identical(tool, tmp_path: Path) -> None:
    src = tmp_path / "in" / "SYN0001_filtered.vcf"
    src.parent.mkdir()
    src.write_text(FIXED_HEAD + RECORDS)
    before = src.read_bytes()
    assert tool.main(["--outdir", str(tmp_path / "out"), str(src)]) == 0
    assert src.read_bytes() == before  # the input is not changed
    out = (tmp_path / "out" / src.name).read_text()
    head = [x for x in out.splitlines(keepends=True) if x.startswith("#")]
    assert head[:3] == FIXED_HEAD.splitlines(keepends=True)[:3]
    assert head[-1].startswith("#CHROM") and len(head) == 4 + 26
    assert out.endswith(RECORDS)
    assert (
        hashlib.sha256(out.split(head[-1], 1)[1].encode()).hexdigest()
        == hashlib.sha256(RECORDS.encode()).hexdigest()
    )
    rec = (tmp_path / "out" / tool.RECORD).read_text().splitlines()
    assert rec[0].startswith("# definitions=") and rec[1].split("\t") == list(tool.COLUMNS)
    assert rec[2].split("\t")[5:] == ["26", "OK"]


def test_second_pass_and_complete_header_unchanged(tool, tmp_path: Path) -> None:
    src = tmp_path / "a.vcf"
    src.write_text(FIXED_HEAD + RECORDS)
    assert tool.main(["--outdir", str(tmp_path / "o1"), str(src)]) == 0
    once = (tmp_path / "o1" / "a.vcf").read_bytes()
    assert tool.main(["--outdir", str(tmp_path / "o2"), str(tmp_path / "o1" / "a.vcf")]) == 0
    assert (tmp_path / "o2" / "a.vcf").read_bytes() == once
    assert (tmp_path / "o2" / tool.RECORD).read_text().splitlines()[2].split("\t")[5] == "0"


def test_only_missing_definitions_added(tool) -> None:
    dp = '##INFO=<ID=DP,Number=1,Type=Integer,Description="kept as it is">\n'
    data = (FIXED_HEAD.replace("#CHROM", dp + "#CHROM", 1) + RECORDS).encode()
    new, added = tool.restore(data, tool.read_definitions(tool.DEFINITIONS), "x")
    assert added == 25 and new.decode().count("##INFO=<ID=DP,") == 1 and dp in new.decode()


def test_undefined_key_refused(tool, tmp_path: Path) -> None:
    src = tmp_path / "b.vcf"
    src.write_text(FIXED_HEAD + RECORDS.replace("FQ=-99", "FQ=-99;XYZ=1"))
    assert tool.main(["--outdir", str(tmp_path / "out"), str(src)]) == 1
    assert not (tmp_path / "out" / "b.vcf").exists()
    assert "INFO/XYZ" in (tmp_path / "out" / tool.RECORD).read_text()


def test_run_folder_keeps_relative_paths(tool, tmp_path: Path) -> None:
    run = run_folder(tmp_path)
    assert tool.main(["--outdir", str(tmp_path / "out"), "--run-folder", str(run)]) == 0
    got = sorted(p.relative_to(tmp_path / "out").as_posix() for p in (tmp_path / "out").rglob("*.vcf"))
    assert got == [
        "6_Variant_Call/SYN0001.recall_nodp.vcf",
        "6_Variant_Call/SYN0001_filtered.vcf",
        "chunks/c01/interpret/6_Variant_Call/SYN0002.recall_v1filters.vcf",
    ]


def test_refusals(tool, tmp_path: Path) -> None:
    src = tmp_path / "c.vcf"
    src.write_text(FIXED_HEAD + RECORDS)
    assert tool.main(["--outdir", str(tmp_path), str(src)]) == 2  # the input folder
    gz = tmp_path / "d.vcf.gz"
    gz.write_bytes(b"\x1f\x8b")
    assert tool.main(["--outdir", str(tmp_path / "o"), str(gz)]) == 2
    assert tool.main(["--outdir", str(tmp_path / "o"), str(src)]) == 0
    assert tool.main(["--outdir", str(tmp_path / "o"), str(src)]) == 2  # no overwrite
    nohead = tmp_path / "e.vcf"
    nohead.write_text(RECORDS)
    assert tool.main(["--outdir", str(tmp_path / "o3"), str(nohead)]) == 1


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_bcftools_norm_reads_the_restored_file(tool, tmp_path: Path) -> None:
    old = tmp_path / "old.vcf"
    old.write_text(FIXED_HEAD + RECORDS)
    assert tool.main(["--outdir", str(tmp_path / "out"), str(old)]) == 0
    env = {"OMP_NUM_THREADS": "1", "PATH": str(Path(shutil.which("bcftools")).parent)}

    def norm(path: Path) -> int:
        return subprocess.run(
            ["bcftools", "norm", "-m", "-any", "-Ov", "-o", str(path) + ".norm", str(path)],
            env=env,
            capture_output=True,
            check=False,
        ).returncode

    assert norm(old) != 0
    assert norm(tmp_path / "out" / "old.vcf") == 0
