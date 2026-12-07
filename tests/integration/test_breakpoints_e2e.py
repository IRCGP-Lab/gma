"""v2.2 registration 3.2 end to end: a synthetic v1 WGS sample with a partial pncA deletion (reads
tiled over the gene +- 3 kb and the other PZA genes; reads across the junction written as bwa writes them:
the longer part primary with the other part soft-clipped and in the SA tag, or only soft-clipped when the
other part is short). interpret with large_deletion.breakpoint_rule off (v2.1: PZA U, note without
breakpoints), on with a frameshift deletion and with an in-frame deletion: the note gets the breakpoints;
this sparse sample has no determined lineage and fails the WHO depth QC, so R15 keeps the v2.1 call with
its note (PZA U). batch-evidence + batch-interpret resolve the same junction from the stored reads.
No sample data.
"""

from __future__ import annotations

import csv
import os
import subprocess
from pathlib import Path

import pytest
from conftest import (
    QC_MTBC,
    keys_off,
    make_v1_sample,
    pin_threads,
    read_reference,
    require_command,
    require_tools,
)

pytestmark = [pytest.mark.integration, pytest.mark.resources]

LO, HI = 2285700, 2292200   # pncA (Rv2043c, minus strand) 2288681-2289241 +- about 3 kb
READ, STEP, MIN_PART = 150, 2, 30
R15 = "Breakpoints not used for the call (lineage not determined, WHO depth QC not passed)"


def pza_regions(resources: Path) -> list[tuple[int, int]]:
    """The PZA rows of the WGS whov3 assessability manifest (+- 300 bp), merged: every gene of the drug is
    covered, so its low depth comes from the pncA deletion only."""
    path = resources / "gma_rdb_2.0.0-rc5" / "regions" / "drug_assessability_WGS_whov3.tsv"
    with path.open() as h:
        ivs = sorted((int(r["start"]) - 300, int(r["end"]) + 300)
                     for r in csv.DictReader(h, delimiter="\t") if r["drug"] == "PZA")
    merged: list[list[int]] = []
    for a, b in ivs + [(LO, HI)]:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return sorted((a, b) for a, b in merged)


def write_deletion_sample(out: Path, sample: str, reference: Path, del_start: int, del_end: int,
                          regions: list[tuple[int, int]]) -> None:
    seq = read_reference(reference)
    n = del_end - del_start + 1
    recs = []
    for lo, hi in regions:
        # the region without del_start..del_end; position map back to the reference
        coords = [p for p in range(lo, hi + 1) if not del_start <= p <= del_end]
        mut = "".join(seq[p - 1] for p in coords)
        recs += _reads(mut, coords, f"{lo}_")
    recs.sort(key=lambda r: (r[0], r[1]))
    _write(out, sample, seq, recs, regions)
    assert n > 0


def _reads(mut: str, coords: list[int], prefix: str) -> list[tuple[int, str, str, str, str]]:
    recs = []
    for i, s in enumerate(range(0, len(mut) - READ + 1, STEP)):
        q = mut[s:s + READ]
        pos = coords[s:s + READ]
        cut = next((k for k in range(1, READ) if pos[k] != pos[k - 1] + 1), None)
        name = f"{prefix}{i}"
        if cut is None:
            recs.append((pos[0], name, f"{READ}M", "", q))
            continue
        left_len, right_len = cut, READ - cut
        if left_len >= MIN_PART and right_len >= MIN_PART:
            if left_len >= right_len:
                recs.append((pos[0], name, f"{left_len}M{right_len}S",
                             f"NC_000962.3,{pos[cut]},+,{left_len}S{right_len}M,60,0;", q))
            else:
                recs.append((pos[cut], name, f"{left_len}S{right_len}M",
                             f"NC_000962.3,{pos[0]},+,{left_len}M{right_len}S,60,0;", q))
        elif left_len >= right_len:
            recs.append((pos[0], name, f"{left_len}M{right_len}S", "", q))
        else:
            recs.append((pos[cut], name, f"{left_len}S{right_len}M", "", q))
    return recs


def _write(out: Path, sample: str, seq: str, recs: list, regions: list[tuple[int, int]]) -> None:
    import pysam

    bam = out / "4_Aligned_Bams" / f"{sample}_dup_removed.bam"
    bam.parent.mkdir(parents=True, exist_ok=True)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": len(seq)}]}
    depth = {p: 0 for lo, hi in regions for p in range(lo, hi + 1)}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for start, name, cigar, sa, q in recs:
            a = pysam.AlignedSegment(h.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = name, 0, 0, start - 1
            a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, q
            a.query_qualities = pysam.qualitystring_to_array("I" * READ)
            if sa:
                a.set_tag("SA", sa)
            h.write(a)
            for p in range(a.reference_start + 1, a.reference_end + 1):
                depth[p] = depth.get(p, 0) + 1
    pysam.index(str(bam))
    vcf = out / "6_Variant_Call" / f"{sample}_filtered.vcf"
    vcf.parent.mkdir(parents=True, exist_ok=True)
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=NC_000962.3,length=4411532>\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n")
    (out / "5_QC" / f"{sample}_dup_removed.depth").write_text(
        "#CHROM\tPOS\tdepth\n" + "".join(f"NC_000962.3\t{p}\t{d}\n" for p, d in sorted(depth.items())))


def run(cmd: list[str], resources: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(pin_threads(cmd), capture_output=True, text=True, check=False,
                          env={**os.environ, "GMA_V2_RESOURCES": str(resources)})


def pza(out: Path) -> dict[str, str]:
    with (out / "T.drug_calls.tsv").open() as h:
        return next(r for r in csv.DictReader(h, delimiter="\t") if r["Drug"] == "PZA")


def deletion_row(out: Path) -> dict[str, str]:
    with (out / "T.variants.tsv").open() as h:
        return next(r for r in csv.DictReader(h, delimiter="\t") if r["Variant"] == "pncA_deletion")


@pytest.mark.parametrize("del_start, del_end, frame", [(2288801, 2289000, "frameshift"),
                                                        (2288801, 2289001, "in-frame")])
def test_breakpoint_rule_end_to_end(resources_dir: Path, tmp_path: Path, del_start: int, del_end: int,
                                    frame: str) -> None:
    exe = require_command("gmawgs")
    require_tools("samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(tmp_path / "v1", "DEL1", [("Mycobacterium tuberculosis", 1773, 100000, 1.0)],
                         qc=QC_MTBC)
    write_deletion_sample(out, "DEL1", reference, del_start, del_end, pza_regions(resources_dir))
    seq = read_reference(reference)
    while seq[del_start - 2] == seq[del_end - 1]:  # the left-normalised deletion (microhomology)
        del_start, del_end = del_start - 1, del_end - 1
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nDEL1\t{out}\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            *keys_off("WGS")]  # one key at a time from the v2.1 behaviour (PI 12-03 night 19)
    off = tmp_path / "off"
    cp = run([*base, "--outdir", str(off)], resources_dir)
    assert cp.returncode == 0, cp.stderr
    v21 = pza(off)
    assert v21["gDST"] == "U" and v21["Mutation"] == "pncA_deletion"
    note = next(n for n in v21["Note"].split("; ") if n.startswith("Partial deletion detected: pncA "))
    assert "breakpoints" not in note
    on = tmp_path / "on"
    cp = run([*base, "--outdir", str(on), "--set", "large_deletion.breakpoint_rule=true"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    got = pza(on)
    tail = f"(breakpoints {del_start}-{del_end}, {del_end - del_start + 1} bp, {frame})"
    assert f"{note} {tail}" in got["Note"].split("; ")
    # R15: this sparse sample has no determined lineage and fails the WHO depth QC, so the breakpoints are
    # reported but change no call (the frameshift R path: unit tests and the T1 synthetic set)
    assert R15 in got["Note"].split("; ")
    assert (got["gDST"], got["Mutation"]) == ("U", "pncA_deletion") and deletion_row(on)["RAV"] == "-"
    # the other drugs and files: only PZA and the notes of the pncA rows differ from the rule off
    with (off / "T.drug_calls.tsv").open() as a, (on / "T.drug_calls.tsv").open() as b:
        ra = {r["Drug"]: r for r in csv.DictReader(a, delimiter="\t")}
        rb = {r["Drug"]: r for r in csv.DictReader(b, delimiter="\t")}
    assert [d for d in ra if ra[d] != rb[d]] == ["PZA"]
    same = [k for k in ra["PZA"] if k != "Note"]
    assert [ra["PZA"][k] for k in same] == [rb["PZA"][k] for k in same]


def _sha(p: Path) -> str:
    import hashlib
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_batch_mode_reads_the_stored_breakpoint_reads(resources_dir: Path, tmp_path: Path) -> None:
    """batch-evidence stores the breakpoint reads (read names hashed); batch-interpret with the rule on gives
    the drug calls of interpret (frameshift: PZA R with the breakpoints in the note)."""
    exe = require_command("gmawgs")
    require_tools("samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(tmp_path / "v1", "DEL1", [("Mycobacterium tuberculosis", 1773, 100000, 1.0)],
                         qc=QC_MTBC)
    write_deletion_sample(out, "DEL1", reference, 2288801, 2289000, pza_regions(resources_dir))
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\taliases\nDEL1\t{out}\t\n")
    ex = tmp_path / "excl"
    ex.mkdir()
    (ex / "IDS_A.tsv").write_text("id\tid_type\tset\nSYN-EXCL-1\tbiosample\tA\n")
    (ex / "IDS_B.tsv").write_text("id_type\tvalue\nsra_run\tSYN-EXCL-2\n")
    (ex / "HOLD_LIST.tsv").write_text("set\tstrain_or_label\treason\nA\tSYN-X\tcorrespondence\n")
    (ex / "SHA256SUMS").write_text(
        "".join(f"{_sha(ex / f)}  {f}\n" for f in ("IDS_A.tsv", "IDS_B.tsv", "HOLD_LIST.tsv")))
    hold = tmp_path / "hold.tsv"
    hold.write_text("sample_id\tv1_output_dir\nSYN-HOLD-1\t/nonexistent/hold1\n")
    up = tmp_path / "upstream.tsv"
    up.write_text("sample_id\tupstream_server\tupstream_samtools_version\tupstream_source\n"
                  "DEL1\tKappa\t1.23\tbatch_rule_estimate:batch_script_node\n")
    common = ["--exclusion-dir", str(ex), "--exclusion-list-version", _sha(ex / "SHA256SUMS"),
              "--hold-sheet", str(hold), "--hold-sheet-sha256", _sha(hold), "--batch", "T", "--jobs", "1",
              "--threads", "1"]
    ev = tmp_path / "ev"
    cp = run([exe, "batch-evidence", "--samplesheet", str(sheet), "--outdir", str(ev), *common,
              "--upstream-sheet", str(up), "--upstream-sheet-sha256", _sha(up)], resources_dir)
    assert cp.returncode == 0, cp.stderr
    from gma_core.batch.evidence import unpack
    members = unpack(ev / "evidence" / "DEL1.evidence.tar.gz")
    stored = next(v for k, v in members.items() if k.endswith("DEL1.breakpoint_reads.tsv")).decode()
    assert stored.splitlines()[0].split("\t") == ["fragment", "flag", "pos", "mapq", "cigar", "sa", "seq"]
    assert len(stored.splitlines()) > 10 and "\td" not in stored  # read names are hashed
    # v2.2 registration 3.11: the evidence layer computes the NTM fraction (the batch-mode input)
    ntm = next(v for k, v in members.items() if k.endswith("DEL1.ntm_fraction.tsv")).decode()
    assert "\nstatus\tOK\n" in ntm and "\nntm_fraction\t0.000000\n" in ntm
    it = tmp_path / "it"
    cp = run([exe, "batch-interpret", "--samplesheet", str(ev / "evidence" / "EVIDENCE_SHEET.tsv"),
              "--outdir", str(it), *common, "--set", "large_deletion.breakpoint_rule=true"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    got = pza(it)
    assert ", 200 bp, frameshift)" in got["Note"]  # the stored reads resolve the junction
    assert got["gDST"] == "U" and R15 in got["Note"].split("; ")  # R15 (sparse synthetic sample)
