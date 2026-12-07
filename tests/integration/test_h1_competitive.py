"""H1 option 2: MTBC-specific fragments by competitive alignment (v2.1; PI 11-29 1-2), with bwa on a 5 kb
H37Rv segment and a synthetic NTM copy of it (every 30th base changed, about 97% identity, so that bwa seeds
reach both). No sample data.

(a) fragments drawn from H37Rv are MTBC-specific, fragments from the NTM copy are NTM-specific
(b) a margin larger than the score difference makes them ambiguous
(c) listed positions (coinfection.homologous_positions) are counted; only action mask removes the fragments
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest
from conftest import require_tools

from gma_core.species import competitive as cp

pytestmark = pytest.mark.integration
FIX = Path(__file__).parent.parent / "fixtures" / "h37rv_NC_000962.3_759001-764000.fa"
SWAP = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _seq(path: Path) -> str:
    return "".join(x.strip() for x in path.read_text().splitlines() if not x.startswith(">"))


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _reads(seq: str, tag: str, n: int, rng: random.Random) -> list[tuple[str, str, str]]:
    out = []
    for i in range(n):
        a = rng.randrange(0, len(seq) - 400)
        frag = seq[a:a + 350]
        out.append((f"{tag}{i}", frag[:150], _rc(frag)[:150]))
    return out


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    require_tools("bwa")
    tmp = tmp_path_factory.mktemp("h1")
    mtb = _seq(FIX)
    ntm = "".join(SWAP[b] if i % 30 == 7 and b in SWAP else b for i, b in enumerate(mtb))
    (tmp / "ntm.fa").write_text(">fake_contig\n" + ntm + "\n")
    root = tmp / "ref"
    panel = [cp.PanelRef("Mycobacterium fakeii", "FAKE1", tmp / "ntm.fa", "f" * 64)]
    built = cp.ensure_reference(root, FIX, panel, lambda argv, name: subprocess.run(
        [str(a) for a in argv], check=True, capture_output=True))
    fa, sha = built.fasta, built.sha256
    rng = random.Random(7)
    reads = _reads(mtb, "m", 30, rng) + _reads(ntm, "n", 20, rng)
    r1, r2 = tmp / "r1.fq", tmp / "r2.fq"
    r1.write_text("".join(f"@{q}/1\n{a}\n+\n{'I' * len(a)}\n" for q, a, _ in reads))
    r2.write_text("".join(f"@{q}/2\n{b}\n+\n{'I' * len(b)}\n" for q, _, b in reads))
    sam = tmp / "aln.sam"
    assert cp.single_end_fastq([(1, r1), (2, r2), (1, tmp / "none.fq")], tmp / "se.fq") == 100
    with sam.open("w") as h:
        subprocess.run([str(a) for a in cp.align_argv(fa, tmp / "se.fq", 1)], check=True, stdout=h,
                       stderr=subprocess.DEVNULL)
    return dict(tmp=tmp, fa=fa, sha=sha, sam=sam, reads=reads, mtb=mtb, root=root, panel=panel, key=built.key)


def test_reference_built_once(world) -> None:
    headers = [x for x in world["fa"].read_text().splitlines() if x.startswith(">")]
    assert headers == [">MTB|H37Rv_759001_764000", ">NTM|Mycobacterium_fakeii|FAKE1|fake_contig"]
    assert (world["fa"].parent / "competitive.done").read_text().strip() == world["sha"]
    assert world["fa"].parent == world["root"] / world["key"]
    again = cp.ensure_reference(world["root"], FIX, world["panel"], lambda argv, name: pytest.fail("rebuilt"))
    assert (again.fasta, again.sha256, again.key) == (world["fa"], world["sha"], world["key"])


def test_classification(world) -> None:
    cls = cp.classify(world["sam"], 0.0)
    mtbc = {q: lab for q, lab in cls.labels.items() if q.startswith("m")}
    assert mtbc == {f"m{i}": "mtbc" for i in range(30)}
    ntm = {q: lab for q, lab in cls.labels.items() if q.startswith("n")}
    assert ntm == {f"n{i}": "ntm" for i in range(20)}
    mtb, ntm, sp = cls.scores["m0"]
    assert mtb > ntm > 0 and sp == "Mycobacterium fakeii"
    big = cp.classify(world["sam"], 1000.0)
    assert set(big.labels.values()) == {"ambiguous"}


def test_summary_and_masking(world, tmp_path) -> None:
    cls = cp.classify(world["sam"], 0.0)
    # spans in segment coordinates for the test (fragment start from the read sequence position)
    spans = {q: [(world["mtb"].find(a) + 1, world["mtb"].find(a) + 350)] for q, a, _ in world["reads"]
             if q.startswith("m")}
    genes = [("geneA", 1, 2500), ("geneB", 2501, 5000)]
    fields, keep = cp.summarize(cls, spans, genes, [])
    assert fields["mtbc_specific_fragments"] == "30" and fields["ntm_specific_fragments"] == "20"
    assert fields["masked_mtbc_fragments"] == "0" and len(keep) == 30
    assert fields["mtbc_specific_loci"] in ("1", "2") and fields["fragments_classified"] == "50"
    # listed positions: note only by default (PI 11-29 pm) -> counted, kept; mask (after approval) -> removed
    fields2, keep2 = cp.summarize(cls, spans, genes, [(1, 5000, "all")])
    assert (fields2["mtbc_specific_fragments"], fields2["listed_position_mtbc_fragments"],
            fields2["masked_mtbc_fragments"]) == ("30", "30", "0") and len(keep2) == 30
    fields3, keep3 = cp.summarize(cls, spans, genes, [(1, 5000, "all")], mask=True)
    assert fields3["mtbc_specific_fragments"] == "0" and fields3["masked_mtbc_fragments"] == "30"
    assert not keep3
    pos = tmp_path / "pos.tsv"
    pos.write_text("chrom\tstart\tend\tgene\tnote\nNC_000962.3\t100\t200\tgeneA\thomologous\n")
    assert cp.read_positions(pos) == [(100, 200, "geneA")] and cp.read_positions(None) == []
