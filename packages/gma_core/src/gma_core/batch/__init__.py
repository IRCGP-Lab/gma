"""Batch reinterpretation mode (TB-GPDB; §91): WGS only, MTBC gate, resistance and
lineage (the gma_sdb species second round is not part of it).

Two layers:
    evidence        (gmawgs batch-evidence) the evidence stages of the interpret path (v1_inputs, species,
                    qc, depth, pileup, assessability, variants) and evidence_extract (read-level evidence of
                    every variant record, linkage of every record pair within LINKAGE_MAX_DISTANCE, depth of
                    the large-deletion windows, lineage marker pileup and marker depth - all from the BAM;
                    the v1 depth file is not read: production GMA 1.1.6 deletes it) packed once per sample
                    into evidence/<s>.evidence.tar.gz (deterministic) with EVIDENCE.json (engine identity,
                    stage records, input SHA-256, member SHA-256); evidence/EVIDENCE_SHEET.tsv lists the
                    archives
    interpretation  (gmawgs batch-interpret) evidence_unpack, lineage and judgement from the stored evidence
                    (no BAM, no v1 folder), the summary and batch tables; a gma_rdb / gma_ldb change re-runs
                    only this layer (a change of the large-deletion windows or lineage markers needs a new
                    evidence layer and is refused)
Both commands check the exclusion list (exclusion.py) before any stage runs.
"""
