"""WHO v3 nucleotide-level names -> VCF records (catalogue round trip, F9 step 4-5).

Ported from the GMA database build v2db/vcf/hgvs2vcf.py (NUC_RE, convert_nuc), with the
gene models of gma_rdb (genes.GeneModels) and the pinned reference.
"""

from __future__ import annotations

import re

from .genes import Gene
from .reference import Genome, revcomp

POS = r"[-*]?\d+"
NUC_RE = re.compile(rf"^(?P<p1>{POS})(?:_(?P<p2>{POS}))?(?P<op>[ACGT]>[ACGT]|delins[ACGT]+|"
                    r"del[ACGT]*ins[ACGT]+|del[ACGT]*|dup[ACGT]*|ins[ACGT]+)$")


def split_name(name: str, gene: str) -> tuple[str, str]:
    if name == gene:
        return "rule", name
    if not name.startswith(gene + "_"):
        return "other", name
    rest = name[len(gene) + 1:]
    if rest[:2] in ("c.", "n.", "p."):
        return rest[:2], rest[2:]
    return "rule", rest


def _orient(seq: str, strand: str) -> str:
    return seq if strand == "+" else revcomp(seq)


def convert_nuc(gm: Gene, body: str, genome: Genome) -> dict:
    """dict(kind, pos, ref, alt, status, msg) for a c./n. body such as '-15C>T'."""
    m = NUC_RE.match(body)
    if not m:
        return dict(kind="unparsed", status="parse_error", msg=f"unparsed '{body}'")
    p1, p2, op = m.group("p1"), m.group("p2"), m.group("op")
    try:
        a1 = gm.g(p1)
        a2 = gm.g(p2) if p2 else a1
    except ValueError as e:
        return dict(kind="unparsed", status="parse_error", msg=str(e))
    a, b = min(a1, a2), max(a1, a2)
    if b - a > 100000:
        return dict(kind="unparsed", status="parse_error", msg="span across genome origin")
    seg = genome.fetch(a, b)
    tseg = _orient(seg, gm.strand)
    st, msg = "ok", ""
    if ">" in op:
        if p2:
            return dict(kind="snv", status="parse_error", msg="range with substitution")
        r, al = op.split(">")
        if tseg != r:
            st, msg = "ref_mismatch", f"name ref {r} != genome {tseg}"
        return dict(kind="snv", pos=a, ref=genome.base(a), alt=_orient(al, gm.strand), status=st,
                    msg=msg)
    if op.startswith("dup"):
        s = op[3:]
        if s and s != tseg:
            st, msg = "ref_mismatch", f"dup seq {s} != genome {tseg}"
        return dict(kind="dup" if s else "dup_noseq", pos=b, ref=genome.base(b),
                    alt=genome.base(b) + seg, status=st, msg=msg)
    if op.startswith("ins"):
        s = op[3:]
        if not p2 or b - a != 1:
            return dict(kind="ins", status="parse_error", msg=f"insertion flanks not adjacent ({a},{b})")
        return dict(kind="ins", pos=a, ref=genome.base(a), alt=genome.base(a) + _orient(s, gm.strand),
                    status=st, msg=msg)
    if "ins" in op:
        dm = re.match(r"^del([ACGT]*)ins([ACGT]+)$", op)
        dseq, iseq = dm.group(1), dm.group(2)
        if dseq and dseq != tseg:
            st, msg = "ref_mismatch", f"deleted seq {dseq} != genome {tseg}"
        alt = _orient(iseq, gm.strand)
        if len(alt) == len(seg):
            return dict(kind="mnv", pos=a, ref=seg, alt=alt, status=st, msg=msg)
        return dict(kind="delins", pos=a - 1, ref=genome.base(a - 1) + seg,
                    alt=genome.base(a - 1) + alt, status=st, msg=msg)
    s = op[3:]
    if s and s != tseg:
        st, msg = "ref_mismatch", f"deleted seq {s} != genome {tseg}"
    return dict(kind="del" if s else "del_noseq", pos=a - 1, ref=genome.fetch(a - 1, b),
                alt=genome.base(a - 1), status=st, msg=msg)
