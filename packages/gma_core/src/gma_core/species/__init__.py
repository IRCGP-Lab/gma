"""Species identification with gma_sdb (DECISIONS §87, §88, §89; SPEC_gma_sdb_format_v1).

Modules:
    sdb       gma_sdb bundle: MANIFEST check, SPEC format check, tables in memory
    loci      locus judgement (panels and WGS): competitive alignment of the reads to every locus
              allele, read pairs per species, consensus of the dominant species, identity in the
              judgement window x covered region, locus result
    call      locus agreement and categories A-E, group table and exception rules, WGS final call
              with ANI, mixture display (research only)
    wgs       WGS second round: Mycobacteriaceae reads of the first Kraken2 run, gma_sdb Kraken2 and
              Bracken, assembly (SKESA) and ANI (skani)
The MTBC path (gate, lineage, drug calls) is not changed: a sample that passes the MTBC gate is
category E.
"""
