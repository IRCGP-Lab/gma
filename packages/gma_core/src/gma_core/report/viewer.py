"""Read evidence of the report (layout spec 6): an offline read viewer in the HTML and a static picture in the
PDF.

Targets: the variants and deletions that determine an R call (report.content.evidence_targets). Reads come
from the alignment the judgement stage read (provenance/stages/<s>/judgement.json input 'bam': the v1 or run
BAM, or the MTBC-only BAM of an H1 mixed sample) and the reference from its input 'reference'. A run folder
without that BAM (batch mode keeps no alignment) gets no viewer; the report says so.

HTML  igv.js 3.8.10 (report/assets/vendor, inlined) with one selector per target. The data are embedded:
      a FASTA of reference slices (header '>NC_000962.3:<start>-<end> @len=<genome length>', which igv.js
      reads as a slice at its genome position) and one BAM of the reads near the targets (header with the
      genome sequence only, no read group or program line; read names replaced by r1, r2, ... in order; tags
      dropped; at most MAX_FRAGMENTS read pairs per target, chosen by the SHA-256 of the read name, so the
      same run folder gives the same bytes).
PDF   per target an SVG of the read depth over the window (all reads, not the subsample) with the variant
      position marked or the deleted interval shaded.
"""

from __future__ import annotations

import base64
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

CHROM = "NC_000962.3"
GENOME_LENGTH = 4411532
WINDOW = 100          # bases on each side of a variant
DELETION_FLANK = 300  # bases on each side of a deletion region
MAX_FRAGMENTS = 200   # read pairs per target in the embedded BAM
SVG_W, SVG_H, BINS = 520, 96, 260


@dataclass
class Target:
    label: str
    drugs: list[str]
    start: int            # window (1-based, inclusive)
    end: int
    focus_start: int      # the variant or the deleted region
    focus_end: int
    deletion: bool

    @property
    def locus(self) -> str:
        return f"{CHROM}:{self.start}-{self.end}"


def targets(items: list[dict[str, Any]]) -> list[Target]:
    out = []
    for e in items:
        if e.get("deletion"):
            regions = [r for r in str(e.get("regions_raw", "")).split(",") if "-" in r]
            if not regions:
                continue
            a = min(int(r.split("-")[0]) for r in regions)
            b = max(int(r.split("-")[1]) for r in regions)
            lo, hi = max(1, a - DELETION_FLANK), min(GENOME_LENGTH, b + DELETION_FLANK)
            out.append(Target(e["label"], list(e["drugs"]), lo, hi, a, b, True))
        elif e.get("pos"):
            p, ref = int(e["pos"]), str(e.get("ref") or "N")
            lo, hi = max(1, p - WINDOW), min(GENOME_LENGTH, p + WINDOW)
            out.append(Target(e["label"], list(e["drugs"]), lo, hi, p, p + max(len(ref), 1) - 1, False))
    return out


def stage_inputs(outdir: Path, sample: str) -> tuple[Path | None, Path | None]:
    """(BAM, reference) the judgement stage of the sample read; None when not recorded or absent."""
    rec = Path(outdir) / "provenance" / "stages" / sample / "judgement.json"
    if not rec.is_file():
        return None, None
    inputs = json.loads(rec.read_text(encoding="utf-8")).get("inputs", {})

    def path(key: str) -> Path | None:
        p = (inputs.get(key) or {}).get("path")
        if not p:
            return None
        q = Path(p) if Path(p).is_absolute() else Path(outdir) / p
        return q if q.is_file() else None
    return path("bam"), path("reference")


def _fragment_key(name: str) -> str:
    return hashlib.sha256(name.encode()).hexdigest()


def _coverage(reads: list, t: Target) -> list[int]:
    cov = [0] * (t.end - t.start + 1)
    for r in reads:
        for a, b in r.get_blocks():  # 0-based half-open aligned blocks
            for q in range(max(a + 1, t.start), min(b, t.end) + 1):
                cov[q - t.start] += 1
    return cov


def svg(t: Target, cov: list[int]) -> str:
    """The PDF picture of one target: depth bars (binned to at most BINS columns), the focus marked."""
    n = len(cov)
    bins = min(BINS, n)
    size = n / bins
    values = [max(cov[int(i * size):max(int((i + 1) * size), int(i * size) + 1)]) for i in range(bins)]
    top = max(values) or 1
    left, plot_w, plot_h, base = 34, SVG_W - 40, SVG_H - 30, SVG_H - 16
    bw = plot_w / bins
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{SVG_W}" height="{SVG_H}" '
             f'viewBox="0 0 {SVG_W} {SVG_H}" class="cov">']
    fx0 = left + (t.focus_start - t.start) / n * plot_w
    fx1 = left + (t.focus_end - t.start + 1) / n * plot_w
    if t.deletion:
        parts.append(f'<rect x="{fx0:.1f}" y="{base - plot_h}" width="{max(fx1 - fx0, 1):.1f}" '
                     f'height="{plot_h}" fill="#FDECEA"/>')
    for i, v in enumerate(values):
        h = v / top * plot_h
        parts.append(f'<rect x="{left + i * bw:.2f}" y="{base - h:.2f}" width="{max(bw - 0.2, 0.3):.2f}" '
                     f'height="{h:.2f}" fill="#8A94A0"/>')
    if not t.deletion:
        parts.append(f'<line x1="{(fx0 + fx1) / 2:.1f}" y1="{base - plot_h - 2}" x2="{(fx0 + fx1) / 2:.1f}" '
                     f'y2="{base}" stroke="#B42318" stroke-width="1.5"/>')
    parts.append(f'<line x1="{left}" y1="{base}" x2="{left + plot_w}" y2="{base}" stroke="#4A5563" '
                 'stroke-width="0.6"/>')
    parts.append(f'<text x="{left - 4}" y="{base - plot_h + 8}" font-size="9" text-anchor="end" '
                 f'fill="#4A5563">{top}</text>')
    parts.append(f'<text x="{left - 4}" y="{base}" font-size="9" text-anchor="end" fill="#4A5563">0</text>')
    parts.append(f'<text x="{left}" y="{SVG_H - 3}" font-size="9" fill="#4A5563">{t.start:,}</text>')
    parts.append(f'<text x="{left + plot_w}" y="{SVG_H - 3}" font-size="9" text-anchor="end" '
                 f'fill="#4A5563">{t.end:,}</text>')
    parts.append("</svg>")
    return "".join(parts)


def _fasta(reference: Path, ts: list[Target]) -> bytes:
    from ..variants.reference import Genome
    g = Genome(reference)
    out = []
    for t in sorted({(t.start, t.end) for t in ts}):
        seq = g.fetch(t[0], t[1])
        out.append(f">{CHROM}:{t[0]}-{t[1]} @len={GENOME_LENGTH}\n"
                   + "".join(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80)))
    return "".join(out).encode("ascii")


def _bam(bam_path: Path, ts: list[Target]) -> tuple[bytes, dict[int, list[int]], int]:
    """The embedded BAM bytes, the depth of each target (index -> per-position depth) and the reads kept."""
    import pysam
    chosen: dict[str, Any] = {}
    depth: dict[int, list[int]] = {}
    with pysam.AlignmentFile(str(bam_path)) as bam:
        for i, t in enumerate(ts):
            reads = [r for r in bam.fetch(CHROM, t.start - 1, t.end)
                     if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
            depth[i] = _coverage(reads, t)
            names = sorted({r.query_name for r in reads}, key=_fragment_key)[:MAX_FRAGMENTS]
            keep = set(names)
            for r in reads:
                if r.query_name in keep:
                    chosen.setdefault((r.query_name, r.flag, r.reference_start), r)
    order = {name: f"r{i + 1}" for i, name in
             enumerate(sorted({k[0] for k in chosen}, key=_fragment_key))}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CHROM, "LN": GENOME_LENGTH}]}
    with TemporaryDirectory(prefix="gma_report_reads_") as tmp:
        out_path = Path(tmp) / "reads.bam"
        with pysam.AlignmentFile(str(out_path), "wb", header=header) as out:
            for (name, _, _), r in sorted(chosen.items(), key=lambda kv: (kv[1].reference_start,
                                                                          order[kv[0][0]], kv[0][1])):
                a = pysam.AlignedSegment(out.header)
                a.query_name = order[name]
                a.flag = r.flag
                a.reference_id = 0
                a.reference_start = r.reference_start
                a.mapping_quality = r.mapping_quality
                a.cigartuples = r.cigartuples
                if r.next_reference_id == r.reference_id and not r.mate_is_unmapped:
                    a.next_reference_id, a.next_reference_start = 0, r.next_reference_start
                else:
                    a.next_reference_id, a.next_reference_start = -1, -1
                a.template_length = r.template_length
                a.query_sequence = r.query_sequence
                a.query_qualities = r.query_qualities
                out.write(a)
        data = out_path.read_bytes()
    return data, depth, len(chosen)


def build(run, sample: str, items: list[dict[str, Any]]) -> dict[str, Any]:
    """The viewer data of one sample: targets (label, drugs, locus, svg) and the data URIs, or the reason why
    there is no viewer."""
    ts = targets(items)
    if not ts:
        return {"available": False, "reason": "", "targets": []}
    bam, reference = stage_inputs(run.outdir, sample)
    if bam is None or reference is None:
        return {"available": False, "targets": [],
                "reason": "Reads are not available for this run (no alignment file recorded: batch mode "
                          "keeps no reads)."}
    data, depth, kept = _bam(bam, ts)
    fasta = _fasta(reference, ts)
    return {
        "available": True,
        "reason": "",
        "reads_kept": kept,
        "fasta": "data:text/plain;base64," + base64.b64encode(fasta).decode("ascii"),
        "bam": "data:application/octet-stream;base64," + base64.b64encode(data).decode("ascii"),
        "targets": [{"label": t.label, "drugs": ", ".join(t.drugs), "locus": t.locus,
                     "svg": svg(t, depth[i]), "deletion": t.deletion} for i, t in enumerate(ts)],
    }


def igv_js() -> str:
    from .html import assets_dir
    return (assets_dir() / "vendor" / "igv-3.8.10.min.js").read_text(encoding="utf-8")
