"""Variant representation and annotation (F9; DECISIONS §74, §79, §81 F14).

Modules
    reference   pinned reference sequence (NC_000962.3)
    genes       WHO v3 gene models and regions (gma_rdb regions/gene_regions.tsv)
    normalize   bcftools norm -m- plus position-based trimming and left alignment
    hgvs        WHO nucleotide-level names -> VCF records (catalogue round trip)
    recount     allele-specific recount from the v1 BAM (fast path, +-5 kb windows)
    v1vcf       v1 final VCF records and the components of v1 merge products
    mnv         same-codon SNV merging when the alleles share fragments
    annotate    SnpEff 5.2 (gma_rdb DB), WHO-gene selection layer, bcftools csq check
"""
