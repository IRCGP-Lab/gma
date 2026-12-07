"""Normalised VCF of the v1 calls as the engine judges them (v2.1 L14; PI 11-29).

The final VCF (6_Variant_Call/<s>_filtered.vcf) stays as v1 writes it, including the rare records of the
v1 MNV merge whose REF differs from the reference (v1 equivalence L8 and the TB-GPDB E3 comparison read
that file). This file holds the records of 6_Variant_Call/<s>.variants_annotated.tsv that come from the v1
calls (source v1; option D recall candidates are not v1 calls): the components of the v1 records after
bcftools norm -m- and trimming, the same-codon haplotypes (§84) and the nearby merged alleles (v2.1 E4).
Every REF equals the reference (bcftools norm -c e passes). Sites only, sorted by position, REF, ALT;
no date in the header, so the file is byte-identical for identical inputs.
"""

from __future__ import annotations

import csv
from pathlib import Path

from .reference import CHROM, GENOME_LEN

HEADER = [
    "##fileformat=VCFv4.2",
    "##source=GenoMycAnalyzer normalised v1 calls (variants_annotated.tsv, source v1)",
    f"##contig=<ID={CHROM},length={GENOME_LEN}>",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth of the record: spanning fragments for a '
    'haplotype record, reads of the recount pileup otherwise">',
    '##INFO=<ID=ALT_COUNT,Number=1,Type=Integer,Description="Fragments with the haplotype, or reads with '
    'the allele">',
    '##INFO=<ID=VAF,Number=1,Type=Float,Description="Allele VAF of the engine (variants_annotated.tsv '
    'allele_vaf)">',
    '##INFO=<ID=MNV,Number=1,Type=String,Description="Merge kind: haplotype:snv, haplotype:merged, '
    'nearby:single, nearby:merged, phase_not_resolved[:haplotypes_below_floor]">',
    '##INFO=<ID=COMPONENTS,Number=.,Type=String,Description="Components of the record (POS:REF:ALT)">',
    '##INFO=<ID=GROUP,Number=1,Type=String,Description="Codon group or nearby group">',
    '##INFO=<ID=V1_RECORDS,Number=.,Type=String,Description="v1 final VCF records the components come '
    'from (POS:REF:ALT)">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]


def _info(r: dict[str, str]) -> str:
    out = []
    for key, col, typ in (("DP", "depth", "int"), ("ALT_COUNT", "ad_alt", "int"),
                          ("VAF", "allele_vaf", "float"), ("MNV", "mnv", "str"),
                          ("COMPONENTS", "components", "list"), ("GROUP", "codon_group", "str"),
                          ("V1_RECORDS", "v1_records", "list")):
        v = r.get(col, "-")
        if v in ("-", "", "None"):
            continue
        if typ == "list":
            v = ",".join(x for x in v.split(";") if x)
        out.append(f"{key}={v}")
    return ";".join(out) or "."


def normalized_vcf(variants_table: Path) -> str:
    with variants_table.open(encoding="utf-8", newline="") as h:
        rows = [r for r in csv.DictReader(h, delimiter="\t") if r.get("source", "v1") == "v1"]
    rows.sort(key=lambda r: (int(r["pos"]), r["ref"], r["alt"]))
    body = [f"{CHROM}\t{r['pos']}\t.\t{r['ref']}\t{r['alt']}\t.\t.\t{_info(r)}" for r in rows]
    return "\n".join(HEADER + body) + "\n"
