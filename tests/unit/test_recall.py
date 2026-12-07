"""Recall of the v1 calling block for F13 option D (§85; gma_core.variants.recall)."""

from __future__ import annotations

from pathlib import Path

from gma_core.variants import recall as rc

H = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"


def rec(pos: int, ref: str, alt: str, dp: int = 40) -> str:
    return f"NC_000962.3\t{pos}\t.\t{ref}\t{alt}\t200\t.\tDP={dp};DP4=0,0,20,20\tGT\t1\n"


def test_filters_are_the_v1_launcher_text() -> None:
    af, ar = "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])", "(DP4[2]+DP4[3])"
    w, h = rc.V1_BLOCKS["WGS"], rc.V1_BLOCKS["Hyb"]
    assert w.first_filter(False) == f"QUAL <= 30 || DP <= 30 || {af} < 0.75 || {ar} < 4"
    assert w.final_filter(False) == f"DP <= 30 || {af} < 0.01 || {ar} < 4"
    assert h.first_filter(False) == f"QUAL <= 100 || DP <= 50 || {af} < 0.75 || {ar} < 4"
    assert h.final_filter(False) == f"DP <= 20 || {af} < 0.1 || {ar} < 4"
    assert w.first_filter(True) == f"QUAL <= 30 || {af} < 0.75 || {ar} < 4"
    assert h.final_filter(True) == f"{af} < 0.1 || {ar} < 4"
    assert "Amp" not in rc.V1_BLOCKS and w.max_depth == h.max_depth == 8000


def test_merge_adjacent_snvs_as_v1() -> None:
    text = "##x\n" + H + rec(10, "A", "G") + rec(11, "C", "T") + rec(12, "G", "A") + rec(20, "AT", "A") \
        + rec(21, "C", "G") + rec(30, "A", "C")
    out = rc.merge_adjacent_snvs(text).splitlines()
    body = [x.split("\t")[1:5] for x in out if not x.startswith("#")]
    assert out[:2] == ["##x", H.rstrip("\n")]
    # SNV chain merged; an SNV after an indel is appended to it too (v1 behaviour); others unchanged
    assert body == [["10", ".", "ACG", "GTA"], ["20", ".", "ATC", "AG"], ["30", ".", "A", "C"]]


def test_union_keeps_the_first_record_of_a_position() -> None:
    high = [rec(10, "A", "G"), rec(30, "A", "C")]
    low = [rec(10, "A", "T"), rec(20, "C", "T"), rec(20, "C", "A")]
    got = [x.split("\t")[1] + x.split("\t")[4] for x in rc.union_first_per_position(high, low)]
    assert got == ["10G", "20T", "30C"]


def test_windows_and_candidates(tmp_path: Path) -> None:
    rows = [{"start": "100", "end": "102"}, {"start": "6000", "end": "6001"},
            {"start": "50000", "end": "50000"}]
    assert rc.windows(rows) == [(1, 11001), (45000, 55000)]
    g12 = rc.group12_positions(rows)
    v1 = tmp_path / "v1.vcf"
    v1.write_text(H + rec(101, "C", "T"))
    nodp = [rec(101, "C", "T"), rec(102, "G", "A", 15), rec(99, "AC", "A", 12), rec(300, "A", "G", 12)]
    got = [rc.record_key(x) for x in rc.candidates(nodp, v1, g12)]
    assert got == [(102, "G", "A"), (99, "AC", "A")]  # in v1: no; outside Group 1-2: no


def test_canonical_header_has_no_paths_or_dates() -> None:
    head = ["##fileformat=VCFv4.2\n", "##reference=file:///x/y/NC_000962.3.fasta\n",
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw read depth">\n',
            "##bcftools_callCommand=call -c /x/p.bcf; Date=Fri Nov 28 01:02:03 2026\n", H]
    text = rc.canonical_vcf([rec(5, "A", "G")], head, "WGS", "nodp")
    assert "/" not in "".join(x for x in text.splitlines() if x.startswith("##"))
    assert text.endswith(rec(5, "A", "G")) and "Date" not in text
    assert '##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw read depth">\n' in text  # v2.0.1: kept


def test_margin_and_inside() -> None:
    win = [(100, 200), (1500, 1600)]
    assert rc.margin(win, 1000) == [(1, 2600)]
    assert rc.margin([(5000, 6000)], 1000) == [(4000, 7000)]
    body = [rec(99, "A", "G"), rec(150, "A", "G"), rec(1600, "A", "G"), rec(1601, "A", "G")]
    assert [rc.record_key(x)[0] for x in rc.inside(body, win)] == [150, 1600]
    assert rc.mpileup_argv(rc.V1_BLOCKS["WGS"], Path("r.fa"), Path("b.bam"), Path("o.bcf"))[:7] == \
        ["bcftools", "mpileup", "-B", "-d", "8000", "-L", "8000"]  # whole reference: no -R
    assert "-R" not in rc.mpileup_argv(rc.V1_BLOCKS["WGS"], Path("r.fa"), Path("b.bam"), Path("o.bcf"))
