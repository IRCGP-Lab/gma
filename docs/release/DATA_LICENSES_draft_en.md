# GMA 2.0.0 and 2.0.1 — data in the distribution package: sources and licences (draft)

> Draft 2.3, 2026-12-07 (terminal 2; PI decision on the assay pack scope, item 8): the spike-in files and the assay
> BEDs are **not public, given on request** (assay pack 1.0.0, GMA 2.2.1); the panel-derived columns and tables of
> the databases are unchanged in 2.2.1 and are split by the information they show (section "Assay pack"); the GMA
> 1.x conda packages that carry copies are withdrawn by the PI.
>
> Draft 2.2, 2026-12-07 (terminal 2; GMA chat 12-07, assay pack item 8): fields added for the public release of the
> databases: the source of the gma_ldb barcode (local comparison; section "gma_ldb"), the source of each gma_sdb
> table, the WHO third-edition condition inside gma_rdb, a proposed NCBI notice, and the PI decision on the Hyb and
> Amp assay files (assay pack). No database file is changed.
>
> Draft 2.1, 2026-11-28 (terminal 2; PI sync 19, item 3): 2.0.1 ships the same databases as 2.0.0 (gma_rdb
> 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3), so that the databases validated in test550 are those of the
> TB-GPDB runs. The MIT notices A and B are kept in this document, outside the database files (open item 8 settled).
> The licence of the GMA-made gma_sdb tables is decided at the public release; recommendation CC BY 4.0 (open item 4).
>
> Draft 2, 2026-11-27 (terminal 2; PI sync 15, item 3; release checklist C7). Document only.
> - Draft 2 settles the "to be confirmed" items that the local records can settle (input store of the database
>   build, bundle records, GMA 1.x files); the evidence is listed under each item. The items still open need the PI
>   or the GMA 1.x authors, or a network check at the public release; they are collected in the last section.
> - Draft 1, 2026-11-27 (PI sync 11, item 1).
> - Per-file records of the database bundles are authoritative: `gma_rdb_2.0.0-rc5/LICENSES/FILES.tsv` and
>   `SOURCES.tsv`, `gma_ldb_2.0.0-rc2/LICENSES/FILES.tsv` and `SOURCES.tsv`. The licence texts they cite are in each
>   bundle's `LICENSES/`.

## Included in the package (resource root, about 2.52 GB; GB = 10^9 bytes)

### gma_rdb 2.0.0-rc5 (17.8 MB) — resistance catalogue, rules, regions, matching keys

- **WHO catalogue of mutations, third edition** (main document ISBN 978-92-4-012465-3; Web Annexes A and B): the
  graded and ungraded mutation lists, gene coordinates, rules, drugs and regions derived from them. Licence:
  **CC BY-NC-SA 3.0 IGO**; text in `LICENSES/WHO_CC-BY-NC-SA-3.0-IGO.txt`. NonCommercial and ShareAlike apply to the
  derived tables.
- **TB-Profiler tbdb** (https://github.com/jodyphelan/tbdb; commits `fbd11a9`, literature variants
  `additional_mutations.csv`, and `52745ee`, lineage barcode): rows marked as TB-Profiler in the bundle records.
  Licence: **LGPL-3.0**; text in `LICENSES/LGPL-3.0.txt`.
- Large-deletion gene table: cites Gomes et al. 2021.
- **SnpEff database `H37Rv_who`** (`snpeff/`): built with SnpEff 5.2 (MIT) from NCBI RefSeq GCF_000195955.2 (GFF3
  and FASTA, NCBI public data), with the annotation fixes of the WHO pipeline script `fix_gff_for_snpEff.py`
  (re-implemented in the database build). **Settled (draft 2):** that script is in the WHO repository
  `tbsequencing-bioinfoanalysis` (commit `c915024`), whose licence is **MIT, Copyright (c) 2024 World Health
  Organization** (the repository's `LICENSE` in the input store of the database build, SHA-256
  `b86b5fb9bc62113f5705f2aeb8e0a4d62a21ce381068a7df3c177d09e11fbcc6`). The fixes therefore do not carry the
  CC BY-NC-SA licence of the catalogue. Attribution: notice A below.
- **WHO resistance prediction code** (`WHO_PREDICT_CODE` in `SOURCES.tsv`: `predict_resistance_v2.py` of the same
  WHO repository, used as a reference for the rules): **MIT**, same notice A. The bundle records say "see
  repository".
- **WHOCatalogV3 expert-rule input** (`WHOCATALOGV3_ALLELIC` in `SOURCES.tsv`: alr c.-57G>T, from
  https://github.com/Leonardini/WHOCatalogV3 commit `1c4bddee`): **MIT, Copyright (c) 2026 Leonid Chindelevitch**
  (the repository's `LICENSE.md` in the input store). Attribution: notice B below. The bundle records say "see
  repository".
- **Assay BED files** (`assay/`: MycoChase Hyb and Amp targets, spike-in, primers, inserts): GMA 1.x and GMA
  in-house data. Use inside the institute: no restriction known. **Not public; given on request** (PI decision
  2026-12-07, open item 3): the engine reads these files from the **assay pack** (section "Assay pack"), not from
  `assay/`; the copies in `assay/` leave the public gma_rdb release.
- **WHO third-edition condition inside gma_rdb (draft 2.2):** `LICENSES/FILES.tsv` lists CC BY-NC-SA 3.0 IGO for
  40 of the bundle's files (catalogue, drugs, match keys, regions, rules; 19 of them also LGPL-3.0 for TB-Profiler
  positions), and the licence text is in `LICENSES/WHO_CC-BY-NC-SA-3.0-IGO.txt`. A public gma_rdb therefore carries
  the NonCommercial and ShareAlike conditions (open item 7).

### gma_ldb 2.0.0-rc2 (0.09 MB) — lineage markers and names

- Markers of the GMA 1.x lineage caller (v1.3, embedded barcode: 178 positions): GMA 1.x. The caller says "as
  provided" and cites no source; 107 of the 178 positions are also in the tbdb barcode (LGPL-3.0; it records no
  source either). The original literature source: **open item 1**.
- tbdb lineage names (comparison column): **LGPL-3.0**. WHO list rows: **CC BY-NC-SA 3.0 IGO**.
- **Barcode source, local comparison (draft 2.2):**

  | Question | Local evidence | Result |
  |---|---|---|
  | Is the barcode the tbdb `barcode.bed` (LGPL-3.0)? | `lineage_markers.tsv` column `tbdb_match` against tbdb commit `52745ee` (1,111 SNPs): exact 97, label differs 8, allele differs 2, absent 71 of 178 | **No**: 71 of the 178 positions are not in the tbdb barcode, so the GMA 1.x barcode is not a copy of it. LGPL-3.0 applies only to the comparison columns taken from tbdb |
  | Is it the barcode of Napier et al. 2020 (Genome Med 12:114, doi:10.1186/s13073-020-00817-3)? | the gma_ldb `README.md` names this paper as the basis of the v1 core barcode; the v1 caller cites no source; the supplementary barcode table of the paper is not in the input store of the database build | **Open**: a position-by-position comparison with the paper's supplementary table needs that table (network or a copy from the PI). Genome Medicine articles are open access under CC BY 4.0; the terms of the supplementary file are read at the public release |

### gma_sdb 2.0.0-rc3 (2.49 GB) — species and subspecies identification

- 266 genome assemblies from NCBI (`references.tsv`: 258 RefSeq `GCF_`, 8 GenBank `GCA_`; species, subspecies,
  taxid), redistributed as downloaded (gzip FASTA). Derived from them by GMA: locus allele sets and identity
  matrices (rpoB, hsp65, ITS, rrs, gyrB, erm41) and the bundle's own Kraken2 / Bracken database.
- Species group table (`groups/group_table.tsv`) with its literature evidence (for example LPSN, Nouioui et al.
  2018, Oren & Garrity 2019).
- **Source of each table (draft 2.2; gma_sdb 2.0.0-rc4, the bundle of GMA 2.2):**

  | Table | Source | Terms |
  |---|---|---|
  | `genomes/*.fna.gz`, `references.tsv` | NCBI assemblies by accession: 258 RefSeq `GCF_`, 8 GenBank `GCA_` (260 type strains, 4 MTBC references, 2 non-type references); species, subspecies and taxid from NCBI Taxonomy | NCBI public data (notice below) |
  | `synonyms.tsv` | NCBI Taxonomy names (column `source` "NCBI taxonomy scientific name") and GMA report names (decision 87 on the legacy genus name) | NCBI public data; GMA-made rows: open item 4 |
  | `groups/group_table.tsv` | made by GMA; column `evidence` cites the literature (LPSN, Nouioui et al. 2018, Oren & Garrity 2019 and others), NCBI Taxonomy ids, ANI and the loci | GMA-made: open item 4 |
  | `loci/loci_definition.tsv` | made by GMA: H37Rv gene coordinates from the NCBI RefSeq annotation of NC_000962.3 | GMA-made: open item 4 |
  | `loci/<locus>.fasta`, `loci/<locus>.alleles.tsv` | allele sequences cut by GMA from the NCBI assemblies above (contig, start, end of each allele) | NCBI public data (sequences); GMA-made tables: open item 4. The columns `hyb_covered_ranges` and `amp_covered_ranges` are derived from the assay panels (assay pack, section "Assay pack") |
  | `matrices/*.tsv` | pairwise minimum identities computed by GMA from the allele sets; the `.hyb.` and `.amp.` files are computed over the panel-covered ranges | GMA-made: open item 4; the `.hyb.` and `.amp.` files: assay pack |
  | `kraken2/` | Kraken2 and Bracken database built by GMA from the assemblies above with NCBI Taxonomy | NCBI public data (sequences, taxonomy); GMA-made build: open item 4 |
  | `BUILD_INFO.json`, `MANIFEST.tsv` | build records of GMA | GMA-made; the public build leaves out server paths |
- Licence:
  - NCBI data: NCBI places no restrictions on the use or distribution of the data, while submitters may claim
    rights in their data (NCBI policy on its molecular databases). **Settled for the in-house release (draft 2);**
    re-read the NCBI policy text at the public release (network check, open item 6).
  - **The bundle has no licence file.** Proposed text below ("Proposed licence file for gma_sdb"); it goes into the
    bundle at its next build in the database repository (`v2db/build/`; the bundle is not changed in this repository). The licence
    of the GMA-made tables is decided at the public release; **recommendation CC BY 4.0** (open item 4; PI sync 19).
    2.0.1 keeps gma_sdb 2.0.0-rc3 unchanged.

### Reference genome H37Rv (12 MB)

- NC_000962.3 (NCBI RefSeq), with the BWA index files used by GMA 1.x: NCBI public data.

### Kraken2 database `species_v1` for Hyb and Amp (0.9 MB)

- GMA 1.x MycoAnalyzer database (build 2024-02-07; `makedb.sh` of GMA 1.x: `kraken2-build --add-to-library`,
  `--download-taxonomy`, `--build`, then `bracken-build -l 100` to `150`).
- **Settled (draft 2):** the source sequences are 788 NCBI GenBank nucleotide records (405 hsp65, 381 rpoB, 2 other
  records), each named by its GenBank accession in the source FASTA of GMA 1.x (`species.fna`); the taxonomy is
  NCBI Taxonomy. Terms: NCBI public data, as for gma_sdb.

### MTBC taxid lists (`taxonomy/`, 4.1 MB)

- Lists of NCBI Taxonomy identifiers with name and rank (`taxid`, `name`, `rank`), made from the `taxo.k2d` of each
  Kraken2 database. **Settled (draft 2):** they hold NCBI Taxonomy facts only, no sequence or index content of the
  WGS standard database; terms: NCBI public data.

### Upstream files (`upstream/`, 0.02 MB)

- Spike-in FASTA (three sequences `spikein_1` to `spikein_3`, 2,885 bytes) and BWA index, spike-in BEDs, the
  MycoChase Amp v1 BED: GMA 1.x in-house data. The sequence names and the provenance record give no origin of the
  spike-in sequences: **open item 2**. **Not public; given on request** (PI decision 2026-12-07): from GMA 2.2.1
  the engine reads them from the assay pack; the `upstream/` copies are not in the public bundles.

## Assay pack (PI decisions 2026-12-07; drafts 2.2 and 2.3)

- **Spike-in files and assay BEDs: not public, given on request.** They are given as an **assay pack** to users who
  ask for it through GitHub Issues of the public repository (template "Assay pack request"); the pack is delivered
  by an invitation to a private repository.
- Terms of the pack: research use only, no redistribution, cite GMA (the pack's `TERMS.txt`).
- Assay pack 1.0.0 (GMA 2.2.1) holds the twelve files: the Hyb capture BED, the Amp primer and insert BEDs, the
  spike-in FASTA with its BWA index (five files) and its Hyb and Amp BEDs, and the Amp v1 BED (byte-identical to the
  files of GMA 2.2.0). The engine pins the pack (SHA-256 of its `MANIFEST.sha256`).
- WGS needs no pack. Without the pack, the Hyb and Amp commands stop before the analysis (exit code 10) with a
  message that says how to request it; the install self-check then checks WGS only and writes "Hyb/Amp assay pack
  not installed".
- Tables and columns of the databases derived from the panels are not changed in GMA 2.2.1 (the databases are not
  public in 2.2.1). For the public database release they are split by what they show (PI decision 2026-12-07):
  - gene names and whether a gene, variant or marker is covered: may stay public (the `amp_note` column of
    `rules/large_deletion_genes.tsv`, the `hyb_covered` and `amp_covered` columns of gma_ldb `lineage_markers.tsv`,
    the covered / not covered values of `regions/test_scope_group12_variants.tsv`, the per-drug counts of
    `regions/test_scope_group12_*`, and the `.hyb.` and `.amp.` identity matrices of gma_sdb, which hold no
    coordinates);
  - coordinates, sequences, amplicon or probe names: taken out of the public release (the `assay/` BED copies, the
    `uncovered_intervals` of `regions/drug_assessability_{Hyb,Amp}_*`, the `regions/test_scope_{Hyb,Amp}_*` tables,
    the `partial n/m` values of `test_scope_group12_variants.tsv`, and the `hyb_covered_ranges` and
    `amp_covered_ranges` columns of the gma_sdb `loci/*.alleles.tsv` tables).
- Note: the GMA 1.x conda packages `gmahyb` 1.0.0 and `gmaamp` 1.0.0 to 1.0.3 carry byte-identical copies of the Hyb
  capture BED, the spike-in FASTA, its index and BEDs, and the Amp v1 BED (SHA-256 compared on the laboratory server,
  no network); the GMA 2 primer and insert BEDs are not in them. The PI withdraws these packages from the public
  conda channel; users who need them ask through GitHub Issues.

## Proposed NCBI notice (for the public bundles; GMA chat draft 2026-12-07)

```text
Sequence and taxonomy data in this bundle (reference genome NC_000962.3, gma_sdb
reference genomes and loci, the species_v1 Kraken2 database and its taxonomy) were
obtained from NCBI (GenBank, RefSeq, Taxonomy). NCBI places no restrictions on their
use or redistribution; submitters of individual records may hold rights in them.
Accession lists are in <file>. We acknowledge NCBI/NLM as the source of these data.
```

- `<file>`: gma_sdb `references.tsv` (assemblies) and an accession list of the 788 GenBank records of the
  species_v1 database (to be written with the public bundle; the accessions are the sequence names of its source
  FASTA). The NCBI policy wording is read again at the public release (open item 6).

## Not included

- **Kraken2 standard database 2025-10-15** (`K2_DB_standard_251015`, 17 files, 101.5 GB; from the Langmead lab
  Kraken2 index collection; its `library_report.tsv` lists NCBI RefSeq archaea, bacteria, viral and plasmid, the
  human genome and NCBI UniVec_Core).
  - Users obtain it themselves and check the 17 files (names, sizes, SHA-256 pinned in the engine) with
    `scripts/check_kraken2_db.py`. GMA does not redistribute it.
  - The terms of the download page: network check at the public release (open item 5).

## Software

- The conda packages of the two environments carry their own licences (see each package's `info/` in the package
  files and `conda-meta`).
- The GMA 2 engine code: **GPL-3.0-or-later** (SPDX; PI decision 2026-11-27, notation unified 2026-12-05 as GMA
  1.x; distribution plan, section 6, P5). The top-level `LICENSE` (GNU GPL version 3 text, the same bytes as the
  GMA 1.x `LICENSE`) is in the repository from 2.2.0 and goes into the public snapshot.

## Attribution notices

The MIT licence asks that the copyright notice and permission notice be kept with copies of the software. GMA does
not ship the software below; it ships data derived with its help. The notices are kept here as attribution.

- **Notice A** — WHO `tbsequencing-bioinfoanalysis` (commit `c915024f262d9f4dd12fa305c5c168e269387488`):
  `Copyright (c) 2024 World Health Organization`
- **Notice B** — `WHOCatalogV3` (commit `1c4bddee739063a31b410781d418f0e3d75f4a2d`):
  `Copyright (c) 2026 Leonid Chindelevitch`

Permission notice (MIT; the same text in both repositories):

```text
Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```

PI decision (sync 19, item 3): the notices stay in this document, outside the database files; `gma_rdb` is not
rebuilt for them (2.0.1 keeps gma_rdb 2.0.0-rc5).

## Proposed licence file for gma_sdb (for its build at the public release; recommendation CC BY 4.0)

```text
gma_sdb — species and subspecies identification data of GMA 2

1. Genome assemblies (genomes/, listed in references.tsv) are NCBI RefSeq / GenBank records, redistributed as
   downloaded. NCBI places no restrictions on the use or distribution of these data; submitters may claim rights in
   their data (NCBI policy on its molecular databases). Cite the assemblies by their accessions.
2. Tables made by GMA from them (loci/, matrices/, groups/, synonyms.tsv, kraken2/): [licence: decided at the
   public release; recommendation CC BY 4.0].
   The species group table cites its literature sources in its evidence column.
```

## Open items (need the PI, the GMA 1.x authors or a network check)

Who is asked what, in one page (Korean): `docs/plans/V2_LICENSE_OPEN_ITEMS_v1.md`. They do not hold back the
in-house 2.0.0 release; they are settled before the public release (PI sync 16, item 2).

| # | Item | Needed | Local evidence (2026-11-27) |
|---|---|---|---|
| 1 | Literature source of the GMA 1.x lineage barcode (gma_ldb markers, 178 positions) | GMA 1.x authors, or the Napier et al. 2020 supplementary table | no citation in `lineage_call_v1.3.py` ("as provided"); 107/178 positions also in the tbdb barcode, 71 not (draft 2.2: not a copy of the tbdb barcode); the gma_ldb README names Napier et al. 2020 |
| 2 | Origin of the three spike-in sequences | GMA 1.x authors | names `spikein_1` to `spikein_3`; no origin in the files or the provenance record. The files are not public (assay pack on request, PI 2026-12-07), so the question matters only for the pack terms |
| 3 | Public-release terms of the MycoChase assay BEDs (Hyb, Amp, primers, inserts) and the spike-in files | **settled (PI 2026-12-07):** not public, given on request (assay pack 1.0.0, GMA 2.2.1; research use only, no redistribution, cite GMA) | in-house panel data; GMA 1.x conda packages `gmahyb` 1.0.0 and `gmaamp` 1.0.0 to 1.0.3 carry copies of the Hyb BED, spike-in and Amp v1 BED (withdrawn from the channel by the PI) |
| 4 | Licence of the GMA-made tables in gma_sdb (and the licence file at its next build) | PI, at the public release (sync 19) | proposed file above; recommendation CC BY 4.0 |
| 5 | Terms of the Kraken2 standard index download page | network check at the public release | not redistributed by GMA |
| 6 | NCBI policy wording for redistributed assemblies | network check at the public release | NCBI public data |
| 7 | WHO-derived data under CC BY-NC-SA 3.0 IGO in a public release of gma_rdb / gma_ldb | PI (distribution plan 1.1) | licence text in the bundles |
| 8 | MIT notices A and B | **settled (PI sync 19):** in this document only, outside the database files | notices above |
