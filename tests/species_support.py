"""Test support for the species module (TASK step 10, 3-7): the fixture gma_sdb, simulated reads and v1-like
sample folders. Synthetic data only (reads simulated with wgsim and a fixed seed from the fixture mini
genomes of public type assemblies)."""

from __future__ import annotations

import csv
import gzip
import importlib.util
import shutil
import subprocess
from pathlib import Path

from gma_core.config import resolve_config
from gma_core.interpret.species import GATE_DETECTED
from gma_core.resources.taxonomy import TaxidList, read_taxo_k2d, subtree
from gma_core.runner import RunContext, run_pipeline
from gma_core.samplesheet import read_sample_sheet

REPO = Path(__file__).resolve().parents[1]
FIXTURE = REPO / "tests" / "fixtures" / "species_sdb_v1"
TAXONOMY = REPO / "tests" / "fixtures" / "species_sdb_v1_taxonomy"
BRACKEN_HEADER = [
    "name",
    "taxonomy_id",
    "taxonomy_lvl",
    "kraken_assigned_reads",
    "added_reads",
    "new_est_reads",
    "fraction_total_reads",
]
TAXID = {
    "Mycobacterium avium": 1764,
    "Mycobacterium chimaera": 1767,
    "Mycobacterium intracellulare": 1767,
    "Mycobacterium kansasii": 1768,
    "Mycobacterium abscessus": 36809,
    "Mycobacterium tuberculosis": 1773,
}
REF = {
    "avium": "GCF_009741445.1",
    "intracellulare": "GCF_023278525.2",
    "chimaera": "GCF_002219285.1",
    "abscessus": "GCF_061227025.1",
    "bolletii": "GCF_003609715.1",
    "massiliense": "GCF_000497265.2",
    "kansasii": "GCF_000157895.3",
    "persicum": "GCF_002086675.1",
    "fortuitum": "GCF_022179545.1",
    "tuberculosis": "GCF_000195955.2",
}


def build_fixture_db(dest: Path) -> Path:
    """Copy of the repository fixture with its Kraken2 / Bracken database rebuilt (the MANIFEST check of
    load_sdb confirms the rebuild is byte-identical to the fixture build)."""
    spec = importlib.util.spec_from_file_location(
        "build_species_fixture", REPO / "scripts" / "build_species_fixture.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    shutil.copytree(FIXTURE, dest)
    mod.build_kraken(dest, TAXONOMY, dest.parent / "kraken_work")
    shutil.rmtree(dest.parent / "kraken_work")
    return dest


def read_fasta(path: Path) -> dict[str, str]:
    out, name = {}, None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as h:
        for line in h:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            else:
                out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def panel_template(
    sdb: Path, ref_id: str, out: Path, flank: int = 300, cut: dict[str, tuple[int, int]] | None = None
) -> None:
    """Loci of one reference +- flank from its mini genome (panel-like targets). cut: locus -> (start, end)
    allele positions kept for that locus (a locus covered only in part)."""
    genome = read_fasta(sdb / "genomes" / f"{ref_id}.fna.gz")
    recs = []
    for tsv in sorted((sdb / "loci").glob("*.alleles.tsv")):
        locus = tsv.name.split(".")[0]
        if locus == "erm41":
            continue
        with tsv.open() as h:
            for r in csv.DictReader(h, delimiter="\t"):
                if r["ref_id"] != ref_id:
                    continue
                seq = genome[r["contig"]]
                s, e = int(r["start"]), int(r["end"])
                if cut and locus in cut:
                    a, b = cut[locus]
                    length = e - s + 1
                    if r["strand"] == "+":
                        s, e = s + a - 1, s + b - 1
                    else:
                        s, e = s + length - b, s + length - a
                    recs.append((f"{locus}_{r['allele_id'].split('|')[2]}", seq[s - 1 : e]))
                    continue
                recs.append(
                    (f"{locus}_{r['allele_id'].split('|')[2]}", seq[max(0, s - 1 - flank) : e + flank])
                )
    out.write_text("".join(f">{n}\n{s}\n" for n, s in recs))


def simulate(template: Path, pairs: int, seed: int, out1: Path, out2: Path, insert: int = 300) -> None:
    """wgsim reads without mutations (-r 0 -R 0), 150 bp, base error 0.002, fixed seed; appended."""
    t1, t2 = out1.with_suffix(".tmp1"), out2.with_suffix(".tmp2")
    subprocess.run(
        [
            "wgsim",
            "-S",
            str(seed),
            "-N",
            str(pairs),
            "-1",
            "150",
            "-2",
            "150",
            "-d",
            str(insert),
            "-s",
            "30",
            "-e",
            "0.002",
            "-r",
            "0",
            "-R",
            "0",
            str(template),
            str(t1),
            str(t2),
        ],
        check=True,
        capture_output=True,
    )
    for t, o in ((t1, out1), (t2, out2)):
        with o.open("a") as h:
            h.write(t.read_text())
        t.unlink()


def make_sample(
    root: Path,
    sample: str,
    parts: list[tuple[Path, int, int]],
    bracken: list[tuple[str, float]],
    kraken_taxid: int | None = None,
    prefix: str = "",
) -> Path:
    """v1-like output folder: 2_Filtered_Fastq (simulated pairs of each (template, pairs, seed)),
    8_Kraken2/<s>.S.braken (first Bracken run) and, when kraken_taxid is set, the per-read file <s>.kraken
    (every pair classified to that taxid)."""
    out = root / sample / "output"
    (out / "2_Filtered_Fastq").mkdir(parents=True)
    (out / "8_Kraken2").mkdir(parents=True)
    r1, r2 = root / f"{sample}.r1.fq", root / f"{sample}.r2.fq"
    for i, (tpl, n, seed) in enumerate(parts):
        simulate(tpl, n, seed, r1, r2)
        _rename(r1, r2, f"{prefix}p{i}_")
    for src, mate in ((r1, 1), (r2, 2)):
        with (
            src.open("rb") as h,
            gzip.GzipFile(
                out / "2_Filtered_Fastq" / f"{sample}_Filtered_R{mate}.fastq.gz", "wb", mtime=0
            ) as g,
        ):
            g.write(h.read())
    total = sum(n for _, n, _ in parts)
    rows = ["\t".join(BRACKEN_HEADER)]
    for name, frac in bracken:
        rows.append(f"{name}\t{TAXID[name]}\tS\t{int(total * frac)}\t0\t{int(total * frac)}\t{frac:.5f}")
    (out / "8_Kraken2" / f"{sample}.S.braken").write_text("\n".join(rows) + "\n")
    if kraken_taxid is not None:
        with (out / "8_Kraken2" / f"{sample}.kraken").open("w") as h:
            for line in r1.read_text().splitlines()[0::4]:
                name = line[1:].split()[0].removesuffix("/1")
                h.write(
                    f"C\t{name}\tspecies (taxid {kraken_taxid})\t150|150\t{kraken_taxid}:116 |:| "
                    f"{kraken_taxid}:116\n"
                )
    r1.unlink()
    r2.unlink()
    return out


def _rename(r1: Path, r2: Path, prefix: str) -> None:
    """Prefix the read names of the last simulated block (unique names across blocks)."""
    for p in (r1, r2):
        lines = p.read_text().splitlines()
        out = [
            (f"@{prefix}{ln[1:]}" if i % 4 == 0 and not ln[1:].startswith("p") else ln)
            for i, ln in enumerate(lines)
        ]
        p.write_text("\n".join(out) + "\n")


def write_mtbc_list(path: Path) -> TaxidList:
    path.write_text(
        "taxid\tname\trank\n77643\tMycobacterium tuberculosis complex\tspecies group\n"
        "1773\tMycobacterium tuberculosis\tspecies\n"
    )
    import hashlib

    return TaxidList(
        database="fixture",
        path=path,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        taxids=frozenset({"77643", "1773"}),
        names={},
    )


def run_species(
    root: Path,
    assay: str,
    sdb,
    samples: list[str],
    outdir: Path,
    jobs: int = 1,
    sets: dict[str, str] | None = None,
    with_call: bool = True,
) -> list:
    """Species gate stage and the four species stages on v1-like folders (no BAM-based stage)."""
    from gma_core.interpret.species_stages import (
        SpeciesAniStage,
        SpeciesCallStage,
        SpeciesLociStage,
        SpeciesReadsStage,
    )
    from gma_core.interpret.stages import SpeciesStage

    sheet_path = root / f"sheet_{outdir.name}.tsv"
    sheet_path.write_text(
        "sample_id\tv1_output_dir\n" + "".join(f"{s}\t{root / s / 'output'}\n" for s in samples)
    )
    sheet = read_sample_sheet(sheet_path, "interpret")
    cli_set = [f"{k}={v}" for k, v in (sets or {}).items()]
    cfg = resolve_config(
        assay=assay,
        profile={"assay": {"name": assay}, "defaults": {"species.kraken2_db": "fixture", "run.threads": 2}},
        rdb_parameters=[],
        cli_set=cli_set,
    )
    taxids = write_mtbc_list(root / "mtbc_taxids.tsv")
    k2 = sdb.kraken2_db
    family = frozenset(str(n.taxid) for n in subtree(read_taxo_k2d(k2 / "taxo.k2d"), 1762))
    tool_pins = {
        t: "test"
        for t in ("kraken2", "bracken", "minimap2", "samtools", "blastn", "skesa", "skani", "bcftools")
    }
    ctx = RunContext(
        outdir=outdir,
        assay=assay,
        config=cfg,
        sheet=sheet,
        resume=False,
        engine_tools={},
        extra={
            "species_db": sdb,
            "mtbc_taxids": taxids,
            "mtbc_taxids_set": taxids.taxids,
            "family_taxids": family,
            "first_kraken_db": k2,
            "tool_pins": tool_pins,
        },
    )
    stages = [SpeciesStage(), SpeciesReadsStage(), SpeciesLociStage(), SpeciesAniStage()]
    if with_call:
        stages.append(SpeciesCallStage())
    return run_pipeline(ctx, stages, [], jobs=jobs)


def species_of(outdir: Path, sample: str) -> dict[str, str]:
    from gma_core.interpret.judge_stages import read_fields

    return read_fields(outdir / "11_Species" / f"{sample}.species.tsv")


__all__ = [
    "GATE_DETECTED",
    "REF",
    "build_fixture_db",
    "make_sample",
    "panel_template",
    "run_species",
    "species_of",
]
