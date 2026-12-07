"""Amp dropout notes of any targeted gene from the F13 depth (v2.1 E8; PI 11-29)."""

from __future__ import annotations

from pathlib import Path

from gma_core.judge.largedel import amplicon_dropouts

HEAD = "drug\tgene\tlocus_tag\ttier\trole\tevidence\tpart\tstart\tend\ttotal_bp\tcovered_bp\tfraction\t" \
       "uncovered_intervals\n"


def manifest(tmp: Path) -> Path:
    rows = [
        ("BDQ", "geneX", "RvX", "1000", "1399", "-"),
        ("CFZ", "geneX", "RvX", "1000", "1399", "-"),
        ("INH", "geneY", "RvY", "2000", "2299", "-"),
        ("RIF", "geneZ", "RvZ", "3000", "3299", "-"),
        ("EMB", "geneU", "RvU", "4000", "4399", "4100-4199"),  # 100 untargeted positions
        ("PZA", "geneO", "RvO", "5000", "5299", "-"),
    ]
    p = tmp / "m.tsv"
    p.write_text(HEAD + "".join(f"{d}\t{g}\t{lt}\t1\tgrading\tWHO v3\tbody\t{s}\t{e}\t0\t0\t0\t{u}\n"
                                for d, g, lt, s, e, u in rows))
    return p


def test_amplicon_dropouts(tmp_path) -> None:
    depth = {p: 200 for p in range(1, 6000)}
    depth.update({p: 20 for p in range(1200, 1261)})      # geneX: 61 positions at or below 50 -> dropout
    depth.update({p: 30 for p in range(2000, 2300)})      # geneY: every position low -> low coverage
    depth.update({p: 0 for p in range(3100, 3130)})       # geneZ: 30 positions -> shorter than 50
    depth.update({p: 10 for p in range(4080, 4100)})      # geneU: 20 + 20 low positions around the
    depth.update({p: 10 for p in range(4200, 4220)})      #   untargeted stretch: not one run
    depth.update({p: 50 for p in range(5000, 5060)})      # geneO: 60 at exactly 50 -> dropout (<= 50)
    out = amplicon_dropouts(manifest(tmp_path), depth, 50, 50, already=set())
    got = {d.gene: (d.regions, d.drugs, d.notes, d.locus_tag, d.call) for d in out}
    assert got == {
        "geneX": ([(1200, 1260)], ["BDQ", "CFZ"], ["Amplicon dropout: geneX, deletion not excluded"],
                  "RvX", ""),
        "geneO": ([(5000, 5059)], ["PZA"], ["Amplicon dropout: geneO, deletion not excluded"], "RvO", ""),
    }
    assert [d.gene for d in amplicon_dropouts(manifest(tmp_path), depth, 50, 50, {"geneX"})] == ["geneO"]
    assert amplicon_dropouts(manifest(tmp_path), depth, 50, 61, set())[0].gene == "geneX"
    assert amplicon_dropouts(manifest(tmp_path), depth, 50, 62, set()) == []


def test_junction_artefact_note(tmp_path) -> None:
    """v2.1 E8 (PI 11-29 1-1): records inside an insert that overlaps a dropout region get a note only."""
    from types import SimpleNamespace

    from gma_core.interpret.judge_stages import JUNCTION_NOTE, junction_artefact_notes
    from gma_core.judge.largedel import Deletion

    bed = tmp_path / "inserts.bed"
    bed.write_text("NC_000962.3\t999\t1200\tA1\tPool1\nNC_000962.3\t1149\t1400\tA2\tPool2\n"
                   "NC_000962.3\t1999\t2200\tA3\tPool1\n")
    dele = [Deletion("geneX", [(1210, 1300)], False, ["BDQ"], "", "",
                     ["Amplicon dropout: geneX, deletion not excluded"])]
    recs = [SimpleNamespace(pos=1160, ref="C", alt="T", extra_notes=[]),   # inside A2 (overlaps the region)
            SimpleNamespace(pos=1005, ref="G", alt="A", extra_notes=[]),   # A1 only (no overlap)
            SimpleNamespace(pos=2100, ref="G", alt="A", extra_notes=[])]   # A3
    junction_artefact_notes(recs, dele, bed)
    assert [r.extra_notes for r in recs] == [[JUNCTION_NOTE], [], []]
    junction_artefact_notes(recs, [], bed)
    assert recs[0].extra_notes == [JUNCTION_NOTE]


def _bam(path: Path, reads: list[tuple[int, list[tuple[int, int]], str]]) -> Path:
    """Reads (0-based start, CIGAR tuples, base at 1-based position 1160), sorted and indexed."""
    import pysam
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "NC_000962.3", "LN": 4411532}]}
    raw = path.with_suffix(".raw.bam")
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for i, (start, cigar, base) in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            length = sum(n for op, n in cigar if op in (0, 1, 4))
            seq = ["A"] * length
            q, rpos = 0, start
            for op, n in cigar:  # put the base at reference position 1159 (0-based)
                if op == 4:
                    q += n
                elif op == 0:
                    if rpos <= 1159 < rpos + n:
                        seq[q + 1159 - rpos] = base
                    q += n
                    rpos += n
            a.query_name, a.flag, a.reference_id, a.reference_start = f"r{i}", 0x1 | 0x2 | 0x40, 0, start
            a.mapping_quality, a.cigartuples = 60, cigar
            a.next_reference_id, a.next_reference_start, a.template_length = 0, start + 50, 200
            a.query_sequence = "".join(seq)
            a.query_qualities = pysam.qualitystring_to_array("I" * length)
            out.write(a)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    return path


def test_junction_artefact_exclusion(tmp_path) -> None:
    """v2.2 registration 3.5: SNV near a dropout end with soft-clipped alt reads -> left out of the call."""
    from types import SimpleNamespace

    import pysam

    from gma_core.interpret.judge_stages import (
        JUNCTION_EXCLUDED_NOTE,
        JUNCTION_NOTE,
        junction_artefact_exclusions,
    )
    from gma_core.judge.largedel import Deletion

    clipped, plain = [(4, 30), (0, 120)], [(0, 150)]
    reads = [(1100, clipped, "T")] * 8 + [(1100, plain, "T")] * 2 + [(1100, plain, "C")] * 5  # 8/10 clipped
    with pysam.AlignmentFile(str(_bam(tmp_path / "r.bam", reads))) as bam:
        def recs():
            return [SimpleNamespace(pos=1160, ref="C", alt="T", extra_notes=[JUNCTION_NOTE], exclusion=""),
                    SimpleNamespace(pos=1160, ref="CA", alt="C", extra_notes=[JUNCTION_NOTE], exclusion=""),
                    SimpleNamespace(pos=1160, ref="C", alt="T", extra_notes=[], exclusion="")]
        dele = [Deletion("geneX", [(1175, 1300)], False, ["BDQ"], "", "",
                         ["Amplicon dropout: geneX, deletion not excluded"])]
        r = recs()
        assert junction_artefact_exclusions(r, dele, bam, 20, 0.8) == 1  # 15 bp from the end, 0.8 >= 0.8
        assert [x.exclusion for x in r] == [JUNCTION_EXCLUDED_NOTE, "", ""]  # not an SNV; no junction note
        r = recs()
        assert junction_artefact_exclusions(r, dele, bam, 14, 0.8) == 0  # farther than 14
        assert junction_artefact_exclusions(r, dele, bam, 20, 0.81) == 0  # 0.8 < 0.81
        assert junction_artefact_exclusions(r, [], bam, 20, 0.8) == 0  # no dropout
