"""Resistance judgement on gma_rdb (DECISIONS §75, §77, §83): catalogue matching, rules,
drug calls, DR type, lineage. Tables and parameters come from the pinned gma_rdb / gma_ldb
bundles and the resolved configuration; values are not repeated in code.

Modules:
  rdb       gma_rdb tables
  lookup    one variant record -> per-drug hits (Nucleotide -> Nucleotide (overlap) ->
            Amino acid -> Rule; port of the GMA database build v2db/build/lookup.py record_rows)
  evidence  minor-variant evidence criteria (definitions of the minor-variant criteria study)
  phase     fragment-level linkage (epistasis, additive, ahpC)
  largedel  large deletions (v1 method; WGS and Hyb), Amp amplicon dropout
  calls     sample-level rules, drug calls, DR type, notes
  lineage   gma_ldb caller (v1 method) with abstention (§83)
"""
