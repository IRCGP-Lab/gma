"""Variant normalisation (F9 step 4-1; DECISIONS §52, §71).

Records are split into one ALT each and left-aligned with
`bcftools norm -f <ref> -m- -c w`; common bases are then trimmed by POSITION
(the last base of REF against the last base of ALT, then the first bases, one
anchor base kept for indels) and indels are shifted left again. The v1 F9 defect
(RAV_v1.1.py trimmed with str.rstrip(characters), turning GC>GCC into G>G) is not
reproduced: trimming compares bases at positions, never character sets.

`left_normalize` (ported from the GMA database build v2db/annot/refseq.py) is the
independent Python normaliser; every bcftools result is checked against it.
"""

from __future__ import annotations

import subprocess
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

from ..errors import ToolError
from .reference import CHROM, Genome


@dataclass(frozen=True)
class Key:
    pos: int
    ref: str
    alt: str

    def text(self) -> str:
        return f"{self.pos}:{self.ref}:{self.alt}"

    @property
    def kind(self) -> str:
        if len(self.ref) == len(self.alt) == 1:
            return "SNV"
        if len(self.ref) == len(self.alt):
            return "MNV"
        return "INDEL"


def trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Trim common trailing then leading bases position by position (anchor kept)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def left_normalize(pos: int, ref: str, alt: str, genome: Genome) -> Key:
    """Trim, then shift an anchored indel left while its last bases agree."""
    pos, ref, alt = trim(pos, ref, alt)
    if len(ref) != len(alt) and (len(ref) == 1 or len(alt) == 1) and ref[0] == alt[0]:
        while pos > 1:
            if ref[-1] == alt[-1]:
                prev = genome.base(pos - 1)
                ref, alt, pos = prev + ref[:-1], prev + alt[:-1], pos - 1
            else:
                break
    return Key(pos, ref, alt)


@dataclass(frozen=True)
class NormRecord:
    id: str          # input record id (several output records may share it after -m-)
    raw: Key         # the input representation (one ALT)
    key: Key         # normalised
    python_agrees: bool


def write_vcf(records: Iterable[tuple[str, int, str, str]], path: Path) -> None:
    """records: (id, pos, ref, alt) with alt possibly comma-separated."""
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID={CHROM},length=4411532>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for rid, pos, ref, alt in sorted(records, key=lambda r: (r[1], r[0])):
        lines.append(f"{CHROM}\t{pos}\t{rid}\t{ref}\t{alt}\t.\t.\t.")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def norm_argv(reference: Path, vcf_in: Path, vcf_out: Path) -> list:
    return ["bcftools", "norm", "--no-version", "-f", reference, "-m-", "-c", "w", "-Ov", "-o",
            vcf_out, vcf_in]


def bcftools_normalize(records: Sequence[tuple[str, int, str, str]], genome: Genome, work: Path,
                       runner=None) -> list[NormRecord]:
    """Normalise (id, pos, ref, alt[,alt]) records. runner(argv, log_name, stdout_path)
    runs a tool (the stage's run_tool); without it subprocess is used."""
    work.mkdir(parents=True, exist_ok=True)
    vin, vout = work / "norm_in.vcf", work / "norm_out.vcf"
    write_vcf(records, vin)
    argv = norm_argv(genome.path, vin, vout)
    if runner is not None:
        runner(argv, "bcftools_norm", None)
    else:
        proc = subprocess.run([str(a) for a in argv], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise ToolError(f"bcftools norm failed: {proc.stderr[-500:]}", argv=argv,
                            returncode=proc.returncode)
    raw_alts = {}
    for rid, pos, ref, alt in records:
        for a in alt.split(","):
            raw_alts.setdefault(rid, []).append(Key(pos, ref, a))
    out = []
    for line in vout.read_text(encoding="ascii").splitlines():
        if line.startswith("#"):
            continue
        c = line.split("\t")
        rid, pos, ref, alt = c[2], int(c[1]), c[3], c[4]
        p2, r2, a2 = trim(pos, ref, alt)
        key = left_normalize(p2, r2, a2, genome)
        candidates = raw_alts[rid]
        raw = next((k for k in candidates
                    if left_normalize(k.pos, k.ref, k.alt, genome) == key), candidates[0])
        py = left_normalize(raw.pos, raw.ref, raw.alt, genome)
        out.append(NormRecord(rid, raw, key, py == key))
    return out
