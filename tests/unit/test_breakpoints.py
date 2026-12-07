"""v2.2 registration 3.2: breakpoints of a large deletion from split and soft-clipped reads
(judge.breakpoints) and the per-drug rule (interpret.judge_stages.breakpoint_drug_call, breakpoint_calls).
Synthetic reference and reads; no environment variable is read."""

from __future__ import annotations

import random

import pysam
import pytest

from gma_core.interpret import judge_stages as js
from gma_core.judge import breakpoints as bp
from gma_core.judge import largedel as ld


class Ref:
    """A small reference with the Genome interface the module uses (1-based fetch)."""

    def __init__(self, seq: str) -> None:
        self.seq = seq

    def fetch(self, start: int, end: int) -> str:
        return self.seq[start - 1:end]


def ref_seq(n: int = 4000, seed: int = 7) -> str:
    rnd = random.Random(seed)
    return "".join(rnd.choice("ACGT") for _ in range(n))


SEQ = ref_seq()
REF = Ref(SEQ)
A, B = 1001, 1200  # low-depth region = the true deletion 1001..1200 (200 bp)


def split_read(name: str, left_start: int, left_len: int, right_len: int, del_start: int = A,
               del_end: int = B, inserted: str = "", primary_left: bool = True) -> bp.ReadRec:
    """A read joining ref[left_start .. del_start-1] (+ inserted) + ref[del_end+1 ..] (SA: the other part)."""
    assert left_start + left_len == del_start
    left = REF.fetch(left_start, del_start - 1)
    right = REF.fetch(del_end + 1, del_end + right_len)
    seq = left + inserted + right
    k = len(inserted)
    if primary_left:
        cigar = f"{left_len}M{k + right_len}S"
        sa = f"NC_000962.3,{del_end + 1},+,{left_len + k}S{right_len}M,60,0;"
        return bp.ReadRec(bp.fragment_id(name), 0, left_start, 60, cigar, sa, seq)
    cigar = f"{left_len + k}S{right_len}M"
    sa = f"NC_000962.3,{left_start},+,{left_len}M{k + right_len}S,60,0;"
    return bp.ReadRec(bp.fragment_id(name), 0, del_end + 1, 60, cigar, sa, seq)


def clip_right(name: str, left_start: int, left_len: int, clip: int) -> bp.ReadRec:
    seq = REF.fetch(left_start, A - 1) + REF.fetch(B + 1, B + clip)
    return bp.ReadRec(bp.fragment_id(name), 0, left_start, 60, f"{left_len}M{clip}S", "", seq)


def clip_left(name: str, clip: int, right_len: int) -> bp.ReadRec:
    seq = REF.fetch(A - clip, A - 1) + REF.fetch(B + 1, B + right_len)
    return bp.ReadRec(bp.fragment_id(name), 0, B + 1, 60, f"{clip}S{right_len}M", "", seq)


def expected(start: int = A, end: int = B) -> tuple[int, int]:
    s, e, _ = bp.left_normalise(start, end, "", REF)
    return s, e


def test_split_reads_resolve_the_deletion() -> None:
    reads = [split_read(f"r{i}", A - 100 + i * 7, 100 - i * 7, 50 + i * 7) for i in range(3)]
    got = bp.resolve(reads, (A, B), 100, 3, REF)
    assert got.status == bp.RESOLVED
    j = got.junction
    assert (j.start, j.end, j.inserted, j.fragments) == (*expected(), "", 3)
    assert j.deleted == 200 and j.net == 200
    # the right part as the primary alignment gives the same junction
    reads2 = [split_read(f"q{i}", A - 90, 90, 60, primary_left=False) for i in range(3)]
    assert bp.resolve(reads2, (A, B), 100, 3, REF).junction == j


def test_soft_clips_alone_resolve_it_and_too_few_do_not() -> None:
    reads = [clip_right("c1", A - 120, 120, 30), clip_right("c2", A - 110, 110, 40), clip_left("c3", 25, 125)]
    got = bp.resolve(reads, (A, B), 100, 3, REF)
    assert got.status == bp.RESOLVED and (got.junction.start, got.junction.end) == expected()
    assert bp.resolve(reads[:2], (A, B), 100, 3, REF).status == bp.UNRESOLVED
    # short clips (below MIN_SOFT_CLIP) are not evidence
    short = [clip_right(f"s{i}", A - 140, 140, 5) for i in range(5)]
    assert bp.resolve(short, (A, B), 100, 3, REF).status == bp.UNRESOLVED


def test_one_fragment_counts_once() -> None:
    r = split_read("same", A - 100, 100, 50)
    mate = clip_left("same", 30, 120)
    assert bp.resolve([r, mate, r], (A, B), 100, 2, REF).status == bp.UNRESOLVED


def test_microhomology_gives_one_junction() -> None:
    # a 3-base repeat on both sides of the deleted interval: reads placing the junction differently agree
    seq = list(SEQ)
    seq[A - 4:A - 1] = list("CAG")   # 998..1000
    seq[B - 3:B] = list("CAG")       # 1198..1200
    ref = Ref("".join(seq))
    left = ref.fetch(A - 100, A - 1)
    right = ref.fetch(B + 1, B + 60)
    read = left + right  # 998..1000 = 1198..1200: deletion 1001..1200 = 998..1197
    one = bp.ReadRec("f1", 0, A - 100, 60, "100M60S", f"NC_000962.3,{B + 1},+,100S60M,60,0;", read)
    two = bp.ReadRec("f2", 0, A - 100, 60, "97M63S", f"NC_000962.3,{B - 2},+,97S63M,60,0;", read)
    # an aligner that put the homology in both parts (overlap of 3 query bases)
    three = bp.ReadRec("f3", 0, A - 100, 60, "100M60S", f"NC_000962.3,{B - 2},+,97S63M,60,0;", read)
    got = bp.resolve([one, two, three], (A, B), 100, 3, ref)
    assert got.status == bp.RESOLVED
    assert (got.junction.start, got.junction.end, got.junction.deleted) == (998, 1197, 200)


def test_complex_deletion_uses_the_net_length() -> None:
    reads = [split_read(f"x{i}", A - 100, 100, 45, inserted="TTTTT") for i in range(3)]
    j = bp.resolve(reads, (A, B), 100, 3, REF).junction
    assert (j.start, j.end, j.inserted, j.deleted, j.net) == (A, B, "TTTTT", 200, 195)


def test_two_supported_junctions_are_unresolved() -> None:
    first = [split_read(f"a{i}", A - 100, 100, 50) for i in range(3)]
    other = [split_read(f"b{i}", A + 20 - 80, 80, 50, del_start=A + 20, del_end=B + 1) for i in range(3)]
    assert bp.resolve(first + other, (A, B), 100, 3, REF).status == bp.UNRESOLVED
    assert bp.resolve(first + other[:2], (A, B), 100, 3, REF).status == bp.RESOLVED


def test_window_limits_the_junction() -> None:
    reads = [split_read(f"w{i}", A - 100, 100, 50) for i in range(3)]
    assert bp.resolve(reads, (A + 150, B), 100, 3, REF).status == bp.UNRESOLVED  # left end 151 bp away


def test_is6110_junction(tmp_path) -> None:
    element = (3001, 3600)
    gff = tmp_path / "g.gff"
    gff.write_text(f"NC_000962.3\tRefSeq\tmobile_genetic_element\t{element[0]}\t{element[1]}\t.\t+\t.\t"
                   "Note=IS6110-1\n")
    mobile = bp.MobileElements.from_gff(gff, REF)
    is_part = REF.fetch(3101, 3140)
    reads = [bp.ReadRec(f"i{i}", 0, A - 100 + i, 60, f"{100 - i}M40S", "",
                        REF.fetch(A - 100 + i, A - 1) + is_part) for i in range(3)]
    got = bp.resolve(reads, (A, B), 100, 3, REF, mobile)
    assert got.status == bp.IS6110
    sa = [bp.ReadRec(f"j{i}", 0, B + 1, 60, f"30S{120}M", "NC_000962.3,3200,+,30M120S,0,0;",
                     "N" * 150) for i in range(3)]
    assert bp.resolve(sa, (A, B), 100, 3, REF, mobile).status == bp.IS6110


def test_pysam_records_round_trip(tmp_path) -> None:
    path = tmp_path / "x.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": len(SEQ)}]}
    recs = sorted([split_read(f"p{i}", A - 100, 100, 50) for i in range(3)]
                  + [bp.ReadRec("plain", 0, 950, 60, "150M", "", REF.fetch(950, 1099))], key=lambda r: r.pos)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, r in enumerate(recs):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = f"read{i}", r.flag, 0, r.pos - 1
            a.mapping_quality, a.cigarstring, a.query_sequence = r.mapq, r.cigar, r.seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(r.seq))
            if r.sa:
                a.set_tag("SA", r.sa)
            out.write(a)
    pysam.index(str(path))
    with pysam.AlignmentFile(str(path)) as bam:
        got = bp.collect(bam, [(A, B)], 100)
    assert len(got) == 3 and all(r.sa for r in got)  # the plain read is not informative
    assert all(len(r.fragment) == 16 for r in got)  # read names only as a hash
    assert [bp.ReadRec.from_row(dict(zip(bp.READ_COLUMNS, r.row(), strict=True))) for r in got] == got
    assert bp.resolve(got, (A, B), 100, 3, REF).status == bp.RESOLVED


@pytest.mark.parametrize(
    "start, end, net, strand, want",
    [
        (1001, 1200, 200, "+", ld.FRAMESHIFT),
        (1001, 1201, 201, "+", ld.IN_FRAME),
        (1001, 1201, 196, "+", ld.FRAMESHIFT),
        (450, 700, 251, "+", ld.START_CODON),
        (1900, 2100, 201, "+", ld.PAST_3PRIME),
        (1900, 2100, 201, "-", ld.START_CODON),
        (400, 600, 201, "-", ld.PAST_3PRIME),
        (2100, 2300, 201, "+", ld.OUTSIDE_GENE),
    ],
)
def test_junction_class(start: int, end: int, net: int, strand: str, want: str) -> None:
    g = ld.GeneSpan("pncA", "Rv2043c", 500, 2000, strand)
    assert ld.junction_class(g, start, end, net) == want


def _bp(start: int, end: int, ins: str = "") -> bp.Breakpoints:
    return bp.Breakpoints((start, end), bp.RESOLVED, bp.Junction(start, end, ins, 3))


def test_breakpoint_drug_call() -> None:
    g = ld.GeneSpan("pncA", "Rv2043c", 500, 2000, "+")
    none = lambda j: None  # noqa: E731
    assert js.breakpoint_drug_call(g, [_bp(1001, 1200)], True, none) == "R"          # frameshift
    assert js.breakpoint_drug_call(g, [_bp(1001, 1200)], False, none) is None        # LoF grade not 1-2
    assert js.breakpoint_drug_call(g, [_bp(1001, 1201)], True, none) == "U"          # in-frame
    assert js.breakpoint_drug_call(g, [_bp(1001, 1200)], True, lambda j: "S") == "S"  # R11 first
    assert js.breakpoint_drug_call(g, [_bp(450, 700)], True, lambda j: "S") == "R"   # start codon first
    assert js.breakpoint_drug_call(g, [_bp(1900, 2100)], True, none) is None         # past the 3′ end
    assert js.breakpoint_drug_call(g, [bp.Breakpoints((1, 2), bp.UNRESOLVED)], True, none) is None
    two = [_bp(1001, 1100), _bp(1301, 1400)]
    assert js.breakpoint_drug_call(g, two, True, none) == "R"  # 200 bp in all: frameshift


def test_breakpoint_tail() -> None:
    g = ld.GeneSpan("pncA", "Rv2043c", 500, 2000, "+")
    assert ld.breakpoint_tail(g, _bp(1001, 1200)) == "breakpoints 1001-1200, 200 bp, frameshift"
    assert ld.breakpoint_tail(g, _bp(1001, 1205, "TTT")) == \
        "breakpoints 1001-1205, 202 bp net (205 deleted, 3 inserted), frameshift"
    assert ld.breakpoint_tail(g, _bp(1900, 2100)) == "breakpoints 1900-2100, 201 bp, past 3′ end"
    assert ld.breakpoint_tail(g, bp.Breakpoints((1, 2), bp.UNRESOLVED)) == "breakpoints unresolved"
    assert ld.breakpoint_tail(g, bp.Breakpoints((1, 2), bp.IS6110)) == "breakpoints unresolved (IS6110)"


def _deletion(regions, calls) -> ld.Deletion:
    note = ld.PARTIAL_NOTE.format(gene="pncA", regions=",".join(f"{a}-{b}" for a, b in regions))
    return ld.Deletion("pncA", regions, False, ["PZA"], "", "-", [note], lof_partial=True, lof_r=True,
                       drug_calls=dict(calls), definite_partial=True)


@pytest.mark.parametrize("scope, low, v21, bps, want", [
    ("not_assessable", True, "U", [_bp(1001, 1200)], "R"),     # (a) U -> R, frameshift
    ("not_assessable", False, "", [_bp(1001, 1200)], ""),      # S row outside the v2.1 range
    ("non_r", False, "", [_bp(1001, 1200)], "R"),              # (b) S -> R
    ("non_r", False, "", [_bp(1001, 1201)], "U"),              # (c) S -> U, in-frame
    ("non_r", False, "", [bp.Breakpoints((1001, 1200), bp.UNRESOLVED)], ""),  # (e) S stays
    ("non_r", True, "R", [_bp(1001, 1201)], "R"),              # R stays
])
def test_breakpoint_calls_by_scope(monkeypatch, scope, low, v21, bps, want) -> None:
    monkeypatch.setattr(js, "low_depth_from_deletion", lambda row, deleted, gene: low)
    d = _deletion([(1001, 1200)], {"PZA": v21} if v21 else {})
    spans = {"pncA": ld.GeneSpan("pncA", "Rv2043c", 500, 2000, "+")}
    js.breakpoint_calls([d], [{"drug": "PZA"}], {"pncA"}, spans, {"pncA": bps}, scope, lambda g, x, j: None,
                        None, 50)
    assert d.drug_calls.get("PZA", "") == want
    assert d.r_row_calls == ({"PZA": v21} if v21 else {})  # a row R by a variant keeps the v2.1 call
    assert d.notes[0].startswith("Partial deletion detected: pncA 1001-1200 (breakpoints ")


def test_lineage_associated_deletion_is_not_used_for_r(monkeypatch) -> None:
    monkeypatch.setattr(js, "low_depth_from_deletion", lambda row, deleted, gene: True)
    spans = {"pncA": ld.GeneSpan("pncA", "Rv2043c", 500, 2000, "+")}
    listed = {"pncA": [(980, 1240)]}
    d = _deletion([(1001, 1200)], {"PZA": "R"})
    js.breakpoint_calls([d], [{"drug": "PZA"}], {"pncA"}, spans, {"pncA": [_bp(1001, 1200)]}, "non_r",
                        lambda g, x, j: None, listed, 50)
    assert d.drug_calls == {"PZA": "U"} and d.r_row_calls == {"PZA": "U"}
    assert d.notes[-1] == ld.LINEAGE_ASSOCIATED_NOTE
    far = _deletion([(1001, 1200)], {"PZA": "R"})
    js.breakpoint_calls([far], [{"drug": "PZA"}], {"pncA"}, spans, None, "non_r", lambda g, x, j: None,
                        {"pncA": [(940, 1200)]}, 50)  # left end 61 bp away: not listed
    assert far.drug_calls == {"PZA": "R"} and far.notes == [ld.PARTIAL_NOTE.format(gene="pncA",
                                                                                     regions="1001-1200")]
    lit = ld.Deletion("pncA", [(1001, 1200)], False, ["PZA"], "R", "Literature", ["x"], definite_partial=True)
    js.breakpoint_calls([lit], [], set(), spans, None, "non_r", lambda g, x, j: None, listed, 50)
    assert (lit.call, lit.evidence) == ("U", "-")  # whov3_tbp_lit: the gene call


def test_rule_off_changes_nothing(monkeypatch) -> None:
    monkeypatch.setattr(js, "low_depth_from_deletion", lambda row, deleted, gene: True)
    d = _deletion([(1001, 1200)], {"PZA": "U"})
    before = (dict(d.drug_calls), list(d.notes), d.r_row_calls)
    js.breakpoint_calls([d], [{"drug": "PZA"}], {"pncA"}, {"pncA": ld.GeneSpan("pncA", "x", 500, 2000, "+")},
                        None, "non_r", lambda g, x, j: None, None, 50)
    assert (d.drug_calls, d.notes, d.r_row_calls) == before


def test_sample_condition_r15(tmp_path) -> None:
    from types import SimpleNamespace
    qc = tmp_path / "q.tsv"
    qc.write_text("field\tvalue\nwho_depth_qc\tPASS\n")
    fail = tmp_path / "f.tsv"
    fail.write_text("field\tvalue\nwho_depth_qc\tFAIL\n")
    called = SimpleNamespace(main="lineage4")
    none = SimpleNamespace(main="Not determined (insufficient markers)")
    assert js.sample_condition("WGS", called, qc) is None
    assert js.sample_condition("WGS", called, fail) == ld.WHO_QC_NOT_PASSED
    assert js.sample_condition("WGS", none, fail) == f"{ld.LINEAGE_NOT_DETERMINED}, {ld.WHO_QC_NOT_PASSED}"
    assert js.sample_condition("Hyb", called, None) is None  # Hyb: the lineage only
    assert js.sample_condition("Hyb", none, None) == ld.LINEAGE_NOT_DETERMINED


def test_r15_keeps_the_v21_calls_with_a_note(monkeypatch) -> None:
    monkeypatch.setattr(js, "low_depth_from_deletion", lambda row, deleted, gene: True)
    spans = {"pncA": ld.GeneSpan("pncA", "Rv2043c", 500, 2000, "+")}
    d = _deletion([(1001, 1200)], {"PZA": "U"})
    js.breakpoint_calls([d], [{"drug": "PZA"}], {"pncA"}, spans, {"pncA": [_bp(1001, 1200)]}, "non_r",
                        lambda g, x, j: None, None, 50, ld.LINEAGE_NOT_DETERMINED)
    assert d.drug_calls == {"PZA": "U"}  # the frameshift gives no R in this sample
    assert d.notes[-1] == "Breakpoints not used for the call (lineage not determined)"
    assert "(breakpoints 1001-1200, 200 bp, frameshift)" in d.notes[0]
    # a row R by the v2.1 rule is outside the range: no note
    r = _deletion([(1001, 1200)], {"PZA": "R"})
    js.breakpoint_calls([r], [{"drug": "PZA"}], {"pncA"}, spans, {"pncA": [_bp(1001, 1200)]}, "non_r",
                        lambda g, x, j: None, None, 50, ld.LINEAGE_NOT_DETERMINED)
    assert r.drug_calls == {"PZA": "R"} and not any(n.startswith("Breakpoints not used") for n in r.notes)


def test_design_list_is_pinned_and_read() -> None:
    from gma_core.resources import design_file
    got = ld.read_lineage_associated(design_file("lineage_associated_deletions"))
    assert sorted(got) == ["fbiB", "gid", "pepQ", "tlyA"] and sum(len(v) for v in got.values()) == 7
    assert got["gid"] == [(4407901, 4408042)] and "ethA" not in got
