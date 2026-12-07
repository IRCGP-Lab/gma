# Test fixtures (synthetic or public reference only)

No sample identifiers and no sample data are kept in this repository.

| File | Content | Source |
|---|---|---|
| `h37rv_NC_000962.3_759001-764000.fa` | M. tuberculosis H37Rv reference, NC_000962.3:759001-764000 (rpoB region, 5,000 bp), contig renamed `H37Rv_759001_764000` | Public NCBI RefSeq NC_000962.3; extracted with `samtools faidx` from the v1 runtime reference `share/GMA/MTB_H37Rv/NC_000962.3.fasta` (SHA-256 5cbe4bc89b04863e7479d9311d1b08df41a3dd735f57bee1847107336e3baeda) |

Region position 2155 is genome position 761155 (rpoB c.1349, codon 450 TCG).
The integration test simulates reads from this region with a fixed seed and
places C>T at that position (rpoB p.Ser450Leu).

## Species module fixture (TASK step 10, 3-1)

| Path | Content | Source |
|---|---|---|
| `species_sdb_v1/` | gma_sdb in the rc1 format (SPEC_gma_sdb_format_v1), version `2.0.0-fixture1`: 10 references (M. tuberculosis H37Rv, M. avium, M. intracellulare, M. chimaera, M. abscessus subsp. abscessus / bolletii / massiliense, M. kansasii, M. persicum, M. fortuitum), loci rpoB, hsp65, ITS, rrs, gyrB, erm41, matrices, indistinguishable pairs, group table, mini genomes (every locus +- 10 kb). Only the content differs from rc1. | Public type / reference assemblies of the input store `gma_sdb_genomes@20261122` (read only), built by `scripts/build_species_fixture.py`. erm41 is SYNTHETIC (seeded random gene; massiliense with the deletion type). |
| `species_sdb_v1_taxonomy/` | NCBI `nodes.dmp` / `names.dmp` pruned to the fixture lineages | `ncbi_taxonomy@20261122` of the input store |

The Kraken2 / Bracken files listed in `species_sdb_v1/MANIFEST.tsv` are not kept in git (a binary database
can match the sample-ID pattern by chance): `tests/species_support.py` rebuilds them with
`build_kraken()` of the builder (Kraken2 2.17.1, Bracken 3.1, --threads 1) and `load_sdb` checks that the
rebuild matches the MANIFEST byte for byte. Kraken2 writes 7 uninitialized padding bytes into `opts.k2d`
(offsets 0x21-0x27); the builder sets them to 0. Test reads are simulated with wgsim (fixed seeds, no
mutations) from the mini genomes.
