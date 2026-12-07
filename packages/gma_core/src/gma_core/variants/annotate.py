"""Annotation: SnpEff 5.2 with the gma_rdb DB, WHO-gene selection layer, bcftools csq check.

Ported from the GMA database build:
  v2db/annot/snpeff_run.py      (ANN parsing; default settings, every ANN entry kept)
  v2db/annot/select_ann.py      (select, EFFECT_MAP, PRIORITY, LoF/silent classes, fbiC repeat
                                 exclusion, dnaA genome-end naming, E. coli RRDR numbering,
                                 split-back of silent codon merges)
  v2db/annot/csq_check.py       (run_csq, csq_check, frameshift sites, PI decision G2)
  v2db/annot/gff_to_csq_gff3.py (Ensembl-style GFF3 for bcftools csq)
with the gene models of gma_rdb (regions/gene_regions.tsv) and the SnpEff database and
GFF of gma_rdb (snpeff/). Other names from the catalogue (conventional names, original
TB-Profiler names) are added when the catalogue is linked (DB step), not here.

SnpEff runs with default settings (`snpEff ann -noStats`; DECISIONS §75); ANN entries
are kept whole (ann_all). The selection layer picks, for every WHO gene region (body or
upstream segment) the variant's affected interval overlaps, the ANN entry of that locus
tag; outside every WHO region the first ANN entry. CSQ_check compares protein-coding
effects only; upstream, rRNA, start-codon variants, names not made by SnpEff and
variants 3' of a frameshift of the same gene in the sample are N/A (§75, G2).
"""

from __future__ import annotations

import gzip
import re
import subprocess
from collections import OrderedDict
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from ..errors import ToolError
from .genes import Gene, GeneModels
from .reference import CHROM, GENOME_LEN, revcomp

ANN_FIELDS = ["allele", "effect", "impact", "gene", "gene_id", "feature_type", "feature_id",
              "biotype", "rank", "hgvs_c", "hgvs_p", "cdna_pos", "cds_pos", "aa_pos", "distance",
              "messages"]
SNPEFF_DB = "H37Rv_who"

EFFECT_MAP = {
    "missense_variant": "missense_variant", "synonymous_variant": "synonymous_variant",
    "stop_gained": "stop_gained", "stop_lost": "stop_lost", "start_lost": "start_lost",
    "initiator_codon_variant": "initiator_codon_variant",
    "start_retained_variant": "initiator_codon_variant",
    "stop_retained_variant": "stop_retained_variant", "frameshift_variant": "frameshift",
    "conservative_inframe_deletion": "inframe_deletion",
    "disruptive_inframe_deletion": "inframe_deletion",
    "conservative_inframe_insertion": "inframe_insertion",
    "disruptive_inframe_insertion": "inframe_insertion",
    "upstream_gene_variant": "upstream_gene_variant",
    "downstream_gene_variant": "downstream_gene_variant",
    "non_coding_transcript_exon_variant": "non_coding_transcript_exon_variant",
    "non_coding_transcript_variant": "non_coding_transcript_exon_variant",
    "transcript_ablation": "transcript_ablation", "feature_ablation": "feature_ablation",
    "exon_loss_variant": "feature_ablation", "intergenic_region": "intergenic_region",
    "intragenic_variant": "intragenic_variant",
}
PRIORITY = ["transcript_ablation", "feature_ablation", "frameshift", "stop_gained", "start_lost",
            "stop_lost", "inframe_deletion", "inframe_insertion", "missense_variant",
            "initiator_codon_variant", "stop_retained_variant", "synonymous_variant",
            "non_coding_transcript_exon_variant", "upstream_gene_variant",
            "downstream_gene_variant", "intragenic_variant", "intergenic_region"]
PROTEIN_EFFECTS = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "inframe_deletion",
                   "inframe_insertion", "transcript_ablation"}
SILENT = {"synonymous_variant", "initiator_codon_variant", "stop_retained_variant"}
LOF = {"feature_ablation", "transcript_ablation", "frameshift", "start_lost", "stop_gained"}
F62 = "CGGCCTAGCCCCGGCGACGATGCCGGGTCGCGGGATGCGGCCCGTTGAGGAGCGGGGCAATCT"
FBIC_EXCLUDED = {(1305494, F62, "C"), (1305494, F62 + F62[1:], "C")}
OTHER_UPSTREAM_MAX = 100
AA1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
       "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
AA3 = {v: k for k, v in AA1.items()}
_CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_AA1 = {a + b + c: _CODE[16 * i + 4 * j + k] for i, a in enumerate("TCAG")
             for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
RRDR = (426, 452)
ECOLI_OFFSET = 81
ECOLI_EFFECTS = {"missense_variant", "stop_gained", "inframe_deletion", "inframe_insertion"}

Runner = Callable[[list, str, Path | None], None]   # (argv, log name, stdout path)


def _run(argv: list, log_name: str, stdout_path: Path | None, cwd: Path | None = None) -> None:
    args = [str(a) for a in argv]
    out = stdout_path.open("w") if stdout_path else subprocess.DEVNULL
    try:
        proc = subprocess.run(args, stdout=out, stderr=subprocess.PIPE, text=True, cwd=cwd,
                              check=False)
    finally:
        if stdout_path:
            out.close()
    if proc.returncode != 0:
        raise ToolError(f"{args[0]} {log_name} failed: {proc.stderr[-800:]}", argv=args,
                        returncode=proc.returncode)


# ---------------------------------------------------------------------------------------------
# SnpEff
def write_records_vcf(records: Sequence[dict], path: Path, genotype: bool = False) -> None:
    """records: dicts with id, pos, ref, alt. genotype=True adds one haploid sample (GT=1)."""
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID={CHROM},length={GENOME_LEN}>"]
    if genotype:
        lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE")
    else:
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    for r in sorted(records, key=lambda r: (int(r["pos"]), r["id"])):
        row = f"{CHROM}\t{r['pos']}\t{r['id']}\t{r['ref']}\t{r['alt']}\t.\t.\t."
        lines.append(row + ("\tGT\t1" if genotype else ""))
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def snpeff_argv(config: Path, vcf: Path) -> list:
    return ["snpEff", "-Xmx2g", "ann", "-noStats", "-noLog", "-c", config, SNPEFF_DB, vcf]


def parse_ann(info: str) -> tuple[str, list[dict]]:
    for kv in info.split(";"):
        if kv.startswith("ANN="):
            out = []
            for entry in kv[4:].split(","):
                f = entry.split("|")
                f += [""] * (len(ANN_FIELDS) - len(f))
                out.append(dict(zip(ANN_FIELDS, f[:len(ANN_FIELDS)], strict=True)))
            return kv[4:], out
    return "", []


def run_snpeff(records: Sequence[dict], config: Path, work: Path,
               runner: Runner | None = None) -> dict[str, tuple[int, str, str, str, list[dict]]]:
    """{id: (pos, ref, alt, raw ANN text, [ANN dicts])}."""
    work.mkdir(parents=True, exist_ok=True)
    vin, vout = work / "snpeff_in.vcf", work / "snpeff_out.vcf"
    write_records_vcf(records, vin)
    argv = snpeff_argv(config, vin)
    if runner is not None:
        runner(argv, "snpeff", vout)
    else:
        _run(argv, "snpeff", vout)
    out = {}
    for line in vout.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        p = line.split("\t")
        raw, anns = parse_ann(p[7])
        out[p[2]] = (int(p[1]), p[3], p[4], raw, anns)
    missing = {r["id"] for r in records} - set(out)
    if missing:
        raise ToolError(f"SnpEff output lacks {len(missing)} records", argv=argv)
    return out


# ---------------------------------------------------------------------------------------------
# selection layer
def normalize_effect(eff: str) -> str:
    parts = [EFFECT_MAP.get(e, e) for e in eff.split("&")]
    return sorted(parts, key=lambda e: PRIORITY.index(e) if e in PRIORITY else len(PRIORITY))[0]


def lt_of(gene_id: str) -> str:
    return gene_id[5:] if gene_id.startswith("gene-") else gene_id


def affected_interval(pos: int, ref: str, alt: str) -> tuple[int, int]:
    if len(ref) == len(alt):
        return pos, pos + len(ref) - 1
    if ref[0] == alt[0]:
        if len(ref) == 1:
            return pos, pos + 1
        return pos + 1, pos + len(ref) - 1
    return pos, pos + len(ref) - 1


def fix_protein_name(hgvs_p: str) -> str:
    """Non-canonical start codons: leading residue written as Met (Annex A)."""
    return re.sub(r"^p\.[A-Z][a-z]{2}1(?=[^0-9]|$)", "p.Met1", hgvs_p)


@dataclass
class Selected:
    gene: str
    locus_tag: str
    who_region: str
    effect_raw: str
    effect: str
    hgvs_c: str
    hgvs_p: str
    name: str
    is_silent: bool
    is_lof: bool
    lof_excluded: str = ""
    source: str = "snpeff"


@dataclass
class Result:
    pos: int
    ref: str
    alt: str
    selected: list[Selected]
    other_names: list[str]
    ann_raw: str = ""
    ann_all: list[dict] = field(default_factory=list)


def display_name(gene: str, effect: str, hgvs_c: str, hgvs_p: str) -> str:
    if effect in PROTEIN_EFFECTS and hgvs_p:
        return f"{gene}_{fix_protein_name(hgvs_p)}"
    if effect == "feature_ablation":
        return f"{gene}_deletion"
    return f"{gene}_{hgvs_c}"


def _make_selected(gm: Gene | None, part: str, ann: dict, pos: int, ref: str, alt: str) -> Selected:
    eff = normalize_effect(ann["effect"])
    gene = gm.gene if gm else ann["gene"]
    in_body = part == "body"
    lof = eff in LOF and in_body
    excl = ""
    if lof and (pos, ref, alt) in FBIC_EXCLUDED:
        lof, excl = False, "fbiC_repeat_deletion_1305494"
    return Selected(gene=gene, locus_tag=gm.locus_tag if gm else lt_of(ann["gene_id"]),
                    who_region=part or "", effect_raw=ann["effect"], effect=eff,
                    hgvs_c=ann["hgvs_c"], hgvs_p=ann["hgvs_p"],
                    name=display_name(gene, eff, ann["hgvs_c"], ann["hgvs_p"]),
                    is_silent=eff in SILENT and in_body, is_lof=lof, lof_excluded=excl)


def dnaA_wrap_name(pos: int, ref: str, alt: str) -> str:
    """dnaA (+ strand, left 1) upstream at the genome end: c.-(GENOME_LEN - POS + 1)."""
    def d(p: int) -> int:
        return GENOME_LEN - p + 1

    if len(ref) == len(alt) == 1:
        return f"c.-{d(pos)}{ref}>{alt}"
    a, b = affected_interval(pos, ref, alt)
    if len(ref) > len(alt) and ref[0] == alt[0]:
        rng = f"-{d(a)}" if a == b else f"-{d(a)}_-{d(b)}"
        return f"c.{rng}del{ref[1:]}"
    if len(alt) > len(ref) and ref[0] == alt[0]:
        return f"c.-{d(pos)}_-{d(pos + 1)}ins{alt[1:]}"
    if len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    rng = f"-{d(a)}" if a == b else f"-{d(a)}_-{d(b)}"
    return f"c.{rng}del{ref}ins{alt}"


def select(pos: int, ref: str, alt: str, anns: list[dict], genes: GeneModels,
           ann_raw: str = "") -> Result:
    a, b = affected_interval(pos, ref, alt)
    regions = genes.regions_overlapping(a, b)
    selected: list[Selected] = []
    used: set[int] = set()
    for gm, part in regions:
        cands = [i for i, x in enumerate(anns) if lt_of(x["gene_id"]) == gm.locus_tag]
        if cands:
            used.add(cands[0])
            selected.append(_make_selected(gm, part, anns[cands[0]], pos, ref, alt))
        elif gm.locus_tag == "Rv0001" and part == "upstream" and a > GENOME_LEN - 400:
            c = dnaA_wrap_name(pos, ref, alt)
            selected.append(Selected("dnaA", "Rv0001", "upstream", "", "upstream_gene_variant", c, "",
                                     f"dnaA_{c}", False, False, source="coordinates"))
        else:
            selected.append(Selected(gm.gene, gm.locus_tag, part, "", "", "", "", "", False, False,
                                     source="missing"))
    if not regions and anns:
        used.add(0)
        selected.append(_make_selected(None, "", anns[0], pos, ref, alt))
    chosen = {s.name for s in selected}
    other: list[str] = []
    for i, x in enumerate(anns):
        if i in used:
            continue
        eff = normalize_effect(x["effect"])
        dist = int(x["distance"]) if x["distance"].isdigit() else 0
        keep = (i == 0) or eff not in ("upstream_gene_variant", "downstream_gene_variant",
                                       "intergenic_region") \
            or (eff == "upstream_gene_variant" and dist <= OTHER_UPSTREAM_MAX)
        if not keep:
            continue
        nm = f"{x['gene']} {x['hgvs_c']}" + (f" {x['hgvs_p']}" if x["hgvs_p"] else "")
        if display_name(x["gene"], eff, x["hgvs_c"], x["hgvs_p"]) in chosen or nm in other:
            continue
        other.append(nm)
    for s in selected:
        ec = ecoli_rrdr_name(s)
        if ec and ec not in other:
            other.append(ec)
    return Result(pos, ref, alt, selected, other, ann_raw, anns)


def fix_synonymous_mnp(res: Result, genes: GeneModels, genome) -> None:
    """SnpEff writes HGVS.p of a synonymous multi-base change as 'p.<n>' with n one above the
    codon (ANN AA.pos holds the codon; e.g. dnaA c.1291_1293delCTTinsTTA: 'p.432', AA.pos
    431/507). Such a selected annotation gets the SNV form 'p.<Aaa><codon><Aaa>' from the reference
    codon (codon 1: Met), when the codon of the change equals AA.pos; otherwise it is left as it is.
    The name of a silent change stays the c. form (display_name)."""
    for s in res.selected:
        if s.effect not in SILENT or not re.fullmatch(r"p\.\d+", s.hgvs_p or ""):
            continue
        g = genes.by_lt.get(s.locus_tag)
        ann = next((x for x in res.ann_all if lt_of(x["gene_id"]) == s.locus_tag
                    and x["hgvs_c"] == s.hgvs_c), None)
        if g is None or ann is None or not ann["aa_pos"]:
            continue
        a, _b = affected_interval(res.pos, res.ref, res.alt)
        k = (a - g.left) // 3 if g.strand == "+" else (g.right - a) // 3
        if int(ann["aa_pos"].split("/")[0]) != k + 1:
            continue
        if g.strand == "+":
            codon = genome.fetch(g.left + 3 * k, g.left + 3 * k + 2)
        else:
            codon = genome.fetch(g.right - 3 * k - 2, g.right - 3 * k)[::-1].translate(_COMP_DNA)
        aa = "Met" if k == 0 else AA3[CODON_AA1[codon.upper()]]
        s.hgvs_p = f"p.{aa}{k + 1}{aa}"


_COMP_DNA = str.maketrans("ACGTacgt", "TGCAtgca")
CODON_PROTEIN_EFFECTS = {"synonymous_variant", "missense_variant", "stop_gained"}


def codon_nomenclature(res: Result, genes: GeneModels, genome) -> None:
    """Same-codon merged change (haplotype record, §84, §85): every selected annotation in a gene body
    gets the nucleotide text c.<start>_<end>del<ref>ins<alt> (coding strand, from the coordinates; the
    WHO catalogue and v1 form, §85);
    inside one codon other than the start codon, a synonymous, missense or stop-gained change gets
    the protein text p.<Aaa><codon><Aaa> (stop '*') from the reference codon, as SnpEff and v1 write
    single-base changes. The name follows (display_name)."""
    a, b = res.pos, res.pos + len(res.ref) - 1
    for s in res.selected:
        g = genes.by_lt.get(s.locus_tag)
        if s.who_region != "body" or g is None or g.is_rna or not (g.left <= a and b <= g.right):
            continue
        if g.strand == "+":
            c1, c2, dele, ins = a - g.left + 1, b - g.left + 1, res.ref, res.alt
        else:
            c1, c2, dele, ins = g.right - b + 1, g.right - a + 1, revcomp(res.ref), revcomp(res.alt)
        s.hgvs_c = f"c.{c1}_{c2}del{dele}ins{ins}"
        k = (c1 - 1) // 3
        if (c2 - 1) // 3 == k and k > 0 and s.effect in CODON_PROTEIN_EFFECTS:
            if g.strand == "+":
                codon = genome.fetch(g.left + 3 * k, g.left + 3 * k + 2).upper()
            else:
                codon = revcomp(genome.fetch(g.right - 3 * k - 2, g.right - 3 * k).upper())
            alt = list(codon)
            for i, base in enumerate(ins):
                alt[c1 - 1 - 3 * k + i] = base
            ra, aa = CODON_AA1[codon], CODON_AA1["".join(alt)]
            s.hgvs_p = f"p.{AA3[ra]}{k + 1}{'*' if aa == '*' else AA3[aa]}"
        s.name = display_name(s.gene, s.effect, s.hgvs_c, s.hgvs_p)


def ecoli_rrdr_name(sel: Selected) -> str:
    """E. coli numbering (codon + 81, one-letter) of rpoB changes inside the RRDR (426-452)."""
    if sel.gene != "rpoB" or sel.who_region != "body" or sel.effect not in ECOLI_EFFECTS \
            or not sel.hgvs_p:
        return ""
    body = sel.hgvs_p[2:]
    nums = [int(n) for n in re.findall(r"(?:[A-Z][a-z]{2}|\*)(\d+)", body)]
    if not nums or not all(RRDR[0] <= n <= RRDR[1] for n in nums):
        return ""
    s = re.sub(r"([A-Z][a-z]{2}|\*)(\d+)",
               lambda m: AA1.get(m.group(1), m.group(1)) + str(int(m.group(2)) + ECOLI_OFFSET), body)
    s = re.sub(r"[A-Z][a-z]{2}", lambda m: AA1.get(m.group(0), m.group(0)), s)
    return f"rpoB {s}"


# ---------------------------------------------------------------------------------------------
# bcftools csq
CSQ_FIELDS = ["consequence", "gene", "transcript", "biotype", "strand", "amino_acid_change",
              "dna_change"]
EFFECT_TO_CSQ = {
    "missense_variant": {"missense"}, "synonymous_variant": {"synonymous"},
    "stop_gained": {"stop_gained"}, "stop_lost": {"stop_lost"},
    "stop_retained_variant": {"stop_retained"}, "frameshift": {"frameshift"},
    "inframe_deletion": {"inframe_deletion", "inframe_altering"},
    "inframe_insertion": {"inframe_insertion", "inframe_altering"},
}
SINGLE_RESIDUE = {"missense_variant", "stop_gained", "synonymous_variant", "stop_lost",
                  "stop_retained_variant"}


def gff3_for_csq(gff_gz: Path, out: Path) -> None:
    """Ensembl-style GFF3 (gene/transcript/exon/CDS with gene:/transcript: IDs) from the
    NCBI-style WHO GFF of gma_rdb (gene, pseudogene, CDS, rRNA/ncRNA/tRNA features)."""
    def amap(s: str) -> OrderedDict:
        return OrderedDict(a.split("=", 1) for a in s.split(";") if "=" in a)

    genes: OrderedDict[str, dict] = OrderedDict()
    cds: dict[str, list] = {}
    rnas: dict[str, tuple] = {}
    with gzip.open(gff_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            a = amap(p[8])
            lt = a.get("locus_tag")
            if not lt:
                continue
            if p[2] in ("gene", "pseudogene"):
                genes[lt] = dict(start=int(p[3]), end=int(p[4]), strand=p[6], name=a.get("Name", lt),
                                 ftype=p[2])
            elif p[2] == "CDS":
                cds.setdefault(lt, []).append((int(p[3]), int(p[4]), p[6], p[7]))
            elif p[2] in ("rRNA", "ncRNA", "tRNA"):
                rnas[lt] = (p[2], int(p[3]), int(p[4]), p[6])
    lines = ["##gff-version 3", f"##sequence-region {CHROM} 1 {GENOME_LEN}"]
    for lt, g in genes.items():
        if lt in cds and g["ftype"] == "gene":
            bt, parts = "protein_coding", sorted(cds[lt])
        elif lt in rnas:
            bt, parts = ("rRNA" if rnas[lt][0] == "rRNA" else "ncRNA"), None
        else:
            continue
        s, e, st = g["start"], g["end"], g["strand"]
        if parts:
            s, e = min(s, parts[0][0]), max(e, parts[-1][1])
        lines.append(f"{CHROM}\tgma\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene:{lt};Name={g['name']};"
                     f"biotype={bt};locus_tag={lt}")
        lines.append(f"{CHROM}\tgma\ttranscript\t{s}\t{e}\t.\t{st}\t.\tID=transcript:{lt};"
                     f"Parent=gene:{lt};Name={g['name']};biotype={bt}")
        if parts:
            for cs, ce, cst, ph in parts:
                lines.append(f"{CHROM}\tgma\texon\t{cs}\t{ce}\t.\t{cst}\t.\tParent=transcript:{lt}")
                lines.append(f"{CHROM}\tgma\tCDS\t{cs}\t{ce}\t.\t{cst}\t{ph}\tParent=transcript:{lt}")
        else:
            lines.append(f"{CHROM}\tgma\texon\t{s}\t{e}\t.\t{st}\t.\tParent=transcript:{lt}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def csq_argv(reference: Path, gff3: Path, vcf: Path, local: bool = False) -> list:
    return ["bcftools", "csq", "-f", reference, "-g", gff3, "--force", "--no-version", "-Ov",
            *(["-l"] if local else []), vcf]


def run_csq(records: Sequence[dict], reference: Path, gff3: Path, work: Path, local: bool = False,
            runner: Runner | None = None) -> dict[str, list[dict]]:
    """Records as one haploid sample (GT=1). {id: [consequence dicts]}; '@POS' resolved."""
    work.mkdir(parents=True, exist_ok=True)
    vin, vout = work / "csq_in.vcf", work / "csq_out.vcf"
    write_records_vcf(records, vin, genotype=True)
    argv = csq_argv(reference, gff3, vin, local)
    if runner is not None:
        runner(argv, "csq", vout)
    else:
        _run(argv, "csq", vout)
    raw: dict[str, list[str]] = {}
    by_pos: dict[int, str] = {}
    for line in vout.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        p = line.split("\t")
        raw[p[2]] = next((kv[5:].split(",") for kv in p[7].split(";") if kv.startswith("BCSQ=")), [])
        by_pos[int(p[1])] = p[2]
    out: dict[str, list[dict]] = {}
    for rid, entries in raw.items():
        res = []
        for e in entries:
            if e.startswith("@"):
                for e2 in raw.get(by_pos.get(int(e[1:]), ""), []):
                    if not e2.startswith("@"):
                        res.append(dict(_csq_fields(e2), via=e))
            else:
                res.append(dict(_csq_fields(e), via=""))
        out[rid] = res
    return out


def _csq_fields(entry: str) -> dict:
    f = entry.split("|")
    return dict(zip(CSQ_FIELDS, f + [""] * (len(CSQ_FIELDS) - len(f)), strict=False))


def _aa_single(hgvs_p: str):
    m = re.match(r"p\.([A-Z][a-z]{2}|\*)(\d+)([A-Z][a-z]{2}|\*|=)?", hgvs_p or "")
    if not m:
        return None
    alt = m.group(3)
    alt = AA1.get(m.group(1), m.group(1)) if alt in (None, "=") else AA1.get(alt, alt)
    return int(m.group(2)), alt


def _csq_single(aa: str):
    m = re.match(r"(\d+)([A-Z*]+)>(\d+)([A-Z*]+)$", aa or "")
    if m:
        return (int(m.group(3)), m.group(4)) if len(m.group(4)) == 1 else None
    m = re.match(r"(\d+)([A-Z*])$", aa or "")
    return (int(m.group(1)), m.group(2)) if m else None


SHIFT_EFFECTS = {"frameshift": "frameshift", "inframe_deletion": "in-frame indel",
                 "inframe_insertion": "in-frame indel"}


def shift_sites(results: dict[str, Result]) -> list[tuple]:
    """Frameshifts and in-frame indels in gene bodies: (key, locus tag, start, end, name,
    label). Changes downstream in the same gene get CSQ_check N/A (DECISIONS §83)."""
    out = []
    for key, res in results.items():
        a, b = affected_interval(res.pos, res.ref, res.alt)
        out += [(key, s.locus_tag, a, b, s.name, SHIFT_EFFECTS[s.effect]) for s in res.selected
                if s.effect in SHIFT_EFFECTS and s.who_region == "body"]
    return out




def _upstream_frameshift(s: Selected, a: int, b: int, key, frameshifts, genes: GeneModels):
    gm = genes.by_lt.get(s.locus_tag)
    if gm is None:
        return None
    for k, lt, fa, fb, name, label in frameshifts:
        if k == key or lt != s.locus_tag:
            continue
        if (gm.strand == "+" and a > fb) or (gm.strand == "-" and b < fa):
            return f"{label} {name}"
    return None


def entry_check(s: Selected, entries: list[dict], a: int, b: int, genes: GeneModels, key=None,
                frameshifts=()) -> tuple[str, str]:
    if not s.who_region:
        return "N/A", "outside WHO regions"
    gm = genes.by_lt.get(s.locus_tag)
    if s.who_region == "upstream":
        return "N/A", "upstream"
    if s.source != "snpeff":
        return "N/A", f"not from SnpEff ({s.source})"
    if gm is not None and gm.is_rna:
        return "N/A", "rRNA"
    sc = gm.start_codon if gm else None
    if s.effect in ("start_lost", "initiator_codon_variant") or (
            sc is not None and a <= (sc + 2 if gm.strand == "+" else sc)
            and b >= (sc if gm.strand == "+" else sc - 2)):
        return "N/A", "start codon"
    fs = _upstream_frameshift(s, a, b, key, frameshifts, genes)
    if fs:
        return "N/A", f"downstream of {fs} (same gene)"
    want = EFFECT_TO_CSQ.get(s.effect)
    if want is None:
        return "disagree", f"selection effect {s.effect} not comparable"
    mine = [c for c in entries if c["transcript"] == s.locus_tag]
    if not mine:
        return "disagree", "no csq consequence for the locus"
    for c in mine:
        types = set(c["consequence"].lstrip("*").split("&"))
        if not (types & want):
            continue
        if s.effect in SINGLE_RESIDUE:
            if _aa_single(s.hgvs_p) == _csq_single(c["amino_acid_change"]):
                return "agree", f"{c['consequence']} {c['amino_acid_change']}"
            continue
        return "agree", f"{c['consequence']} {c['amino_acid_change']} (effect class only)"
    return "disagree", " | ".join(f"{c['consequence']} {c['amino_acid_change']}"
                                  + (f" via {c['via']}" if c["via"] else "") for c in mine)


def csq_check(result: Result, csq_by_id: dict[str, list[dict]], component_ids: Sequence[str],
              genes: GeneModels, key=None, frameshifts=(), phase_unresolved: bool = False
              ) -> tuple[str, list[tuple[str, str, str]]]:
    """CSQ_check of one record. phase_unresolved: a same-codon SNV reported separately
    (DECISIONS §83): N/A with reason phase for its body coding entries."""
    entries, seen = [], set()
    for rid in component_ids:
        for c in csq_by_id.get(rid, []):
            k = tuple(c[f] for f in CSQ_FIELDS)
            if k not in seen:
                seen.add(k)
                entries.append(c)
    a, b = affected_interval(result.pos, result.ref, result.alt)
    per = [(s.name or s.gene, *(("N/A", "same codon, reported separately (phase)")
                                if phase_unresolved and s.who_region == "body"
                                else entry_check(s, entries, a, b, genes, key, frameshifts)))
           for s in result.selected] or [("", "N/A", "outside WHO regions")]
    st = {p[1] for p in per}
    status = "N/A" if st == {"N/A"} else ("disagree" if "disagree" in st else "agree")
    return status, per
