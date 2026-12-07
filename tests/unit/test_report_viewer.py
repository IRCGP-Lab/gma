"""Read viewer of the report (layout spec 6): targets, the embedded BAM and FASTA, the PDF pictures."""

import base64
import json
from types import SimpleNamespace

import pytest

pysam = pytest.importorskip("pysam")

from gma_core.report import viewer  # noqa: E402

VARIANT_POS = 761155
DELETION = (2288681, 2289241)


def _reference(path):
    unit = "ACGTTGCA" * 10
    seq = (unit * (viewer.GENOME_LENGTH // len(unit) + 1))[:viewer.GENOME_LENGTH]
    path.write_text(">NC_000962.3\n" + "".join(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80)))
    return seq


def _bam(path, seq, n_pairs):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": viewer.CHROM, "LN": viewer.GENOME_LENGTH}],
              "RG": [{"ID": "lane1", "SM": "private-sample-name"}],
              "PG": [{"ID": "bwa", "CL": "bwa mem /secret"}]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i in range(n_pairs):
            for mate, start in ((1, VARIANT_POS - 120 + i % 50), (2, VARIANT_POS + 10 + i % 40)):
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"instrument:run:flowcell:{i}"
                a.flag = 0x1 | 0x2 | (0x40 if mate == 1 else 0x80) | (0x20 if mate == 1 else 0x10)
                a.reference_id = 0
                a.reference_start = start
                a.mapping_quality = 60
                a.cigartuples = [(0, 150)]
                a.next_reference_id = 0
                mate_start = VARIANT_POS + 10 + i % 40 if mate == 1 else VARIANT_POS - 120 + i % 50
                a.next_reference_start = mate_start
                a.template_length = 300 if mate == 1 else -300
                a.query_sequence = seq[start:start + 150]
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                a.set_tag("RG", "lane1")
                a.set_tag("NM", 0)
                out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    return path


ITEMS = [
    {"label": "rpoB p.Asp435Val", "drugs": ["RIF"], "pos": str(VARIANT_POS), "ref": "A"},
    {"label": "katG deletion", "drugs": ["INH"], "deletion": True,
     "regions_raw": f"{DELETION[0]}-{DELETION[0] + 100},{DELETION[0] + 200}-{DELETION[1]}"},
]


@pytest.fixture(scope="module")
def outdir(tmp_path_factory):
    root = tmp_path_factory.mktemp("viewer_run")
    seq = _reference(root / "ref.fasta")
    _bam(root / "S1.bam", seq, n_pairs=viewer.MAX_FRAGMENTS + 60)
    stages = root / "provenance" / "stages" / "S1"
    stages.mkdir(parents=True)
    (stages / "judgement.json").write_text(json.dumps(
        {"inputs": {"bam": {"path": "S1.bam"}, "reference": {"path": str(root / "ref.fasta")}}}))
    return root


def test_targets_windows():
    ts = viewer.targets(ITEMS + [{"label": "no position", "drugs": ["EMB"]}])
    assert [t.deletion for t in ts] == [False, True]
    v, d = ts
    assert (v.start, v.end, v.focus_start, v.focus_end) == (VARIANT_POS - 100, VARIANT_POS + 100,
                                                             VARIANT_POS, VARIANT_POS)
    assert (d.focus_start, d.focus_end) == DELETION
    assert (d.start, d.end) == (DELETION[0] - 300, DELETION[1] + 300)
    assert v.locus == f"NC_000962.3:{VARIANT_POS - 100}-{VARIANT_POS + 100}"


def test_viewer_embedded_data_deterministic_and_anonymised(outdir, tmp_path):
    run = SimpleNamespace(outdir=outdir)
    first = viewer.build(run, "S1", ITEMS)
    assert first == viewer.build(run, "S1", ITEMS)
    assert first["available"] and len(first["targets"]) == 2
    assert first["reads_kept"] == 2 * viewer.MAX_FRAGMENTS  # capped per target; the deletion window is empty
    bam_path = tmp_path / "embedded.bam"
    bam_path.write_bytes(base64.b64decode(first["bam"].split(",", 1)[1]))
    with pysam.AlignmentFile(str(bam_path), check_sq=False) as bam:
        header = bam.header.to_dict()
        assert set(header) == {"HD", "SQ"}
        reads = list(bam.fetch(until_eof=True))
    assert {r.query_name for r in reads} == {f"r{i}" for i in range(1, viewer.MAX_FRAGMENTS + 1)}
    assert all(r.get_tags() == [] for r in reads)
    assert [r.reference_start for r in reads] == sorted(r.reference_start for r in reads)
    fasta = base64.b64decode(first["fasta"].split(",", 1)[1]).decode()
    assert fasta.count(">") == 2
    assert f">NC_000962.3:{VARIANT_POS - 100}-{VARIANT_POS + 100} @len=4411532\n" in fasta
    svg_variant, svg_deletion = (t["svg"] for t in first["targets"])
    assert "<line" in svg_variant and 'stroke="#B42318"' in svg_variant
    assert 'fill="#FDECEA"' in svg_deletion


def test_viewer_without_reads(tmp_path):
    out = viewer.build(SimpleNamespace(outdir=tmp_path), "S1", ITEMS)
    assert not out["available"] and "not available" in out["reason"]
    assert viewer.build(SimpleNamespace(outdir=tmp_path), "S1", [])["targets"] == []
