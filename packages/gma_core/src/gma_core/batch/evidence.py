"""Evidence layer and its archive (batch mode, §91; see batch/__init__.py).

evidence_extract (sample, WGS, MTBC gate passed) reads the BAM once more for what the judgement and lineage
stages would read from it:
    <s>.read_evidence.tsv        read-level evidence (judge.evidence) of every variant record of
                                 6_Variant_Call/<s>.variants_annotated.tsv and of every evidence window
                                 (pos, ref, alt; numbers exact: repr, '-' for none)
    <s>.linkage.tsv              fragment linkage (judge.phase) of every ordered pair of record alleles at
                                 most LINKAGE_MAX_DISTANCE apart (a pair further apart has no read through
                                 both sites: spanning 0, lof_absent 0 - the only fields the judgement uses)
    <s>.largedel_depth.tsv       samtools depth -a over the large-deletion windows of the pinned gma_rdb
    <s>.breakpoint_reads.tsv     v2.2 registration 3.2: primary alignments with a clip, an SA tag or a long
                                 CIGAR deletion within BREAKPOINT_EVIDENCE_WINDOW of each end of every
                                 low-depth region of those windows (judge.breakpoints.collect; read names
                                 hashed): the interpretation layer resolves breakpoints with any
                                 large_deletion.breakpoint_window up to that distance
    <s>.lineage_markers.tsv      the v1 call set at the gma_ldb marker positions (bcftools mpileup + call as
                                 the lineage stage), parsed (pos, ref, alt: the VCF header carries a date)
    <s>.lineage_marker_depth.tsv depth at the marker positions from the BAM (samtools depth -aa, the v1
                                 depth-file command restricted to the markers; production GMA 1.1.6
                                 deletes the v1 depth file, so the batch mode does not read it)
    <s>.lineage_marker_ad.tsv    allele counts at the marker positions (bcftools mpileup -a AD | query
                                 '%POS\t[%AD]'; the MTBC mixed-lineage note of the lineage stage, §92 draft
                                 output rule 4)
    <s>.evidence_extract.tsv     counts and the SHA-256 of the windows BED, the marker regions and the
                                 catalogue gene regions (checked by the interpretation layer: a gma_rdb /
                                 gma_ldb with other windows, markers or gene regions needs a new evidence
                                 layer)
Read evidence and linkage are computed only inside the catalogue gene regions of the pinned gma_rdb
(regions/gene_regions.tsv: body and upstream segments of the WHO genes; §92 D7): an evidence key whose
affected interval overlaps no region and a linkage pair with an allele outside them are not stored. The
2,000 bp linkage range is kept.
evidence_pack (sample) writes evidence/<s>.evidence.tar.gz: the outputs of the evidence stages of the sample
and EVIDENCE.json (sample, aliases, engine identity, stage records with input SHA-256, resources, members with
SHA-256); tar members sorted, mtime 0, owner 0, mode 0644; gzip mtime 0 (byte-identical for identical
inputs).
evidence_unpack (sample, interpretation layer) checks EVIDENCE.json and writes the members back to their run
folder paths; lineage and judgement then read the stored evidence (judge_stages, evidence mode).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import tarfile
from pathlib import Path

import pysam

from ..errors import InputError
from ..judge import breakpoints as bpm
from ..judge import largedel
from ..judge import lineage as ln
from ..judge.evidence import Evidence, evidence
from ..judge.lookup import Record
from ..judge.phase import Linkage, Var, linkage_table
from ..judge.rdb import Rdb
from ..runner import BATCH, RunContext, Stage, StageExecution, StagePlan, write_text_atomic
from ..variants.reference import Genome

ARCHIVE_SCHEMA = "gma.evidence_archive.v1"
LINKAGE_MAX_DISTANCE = 2000
BREAKPOINT_EVIDENCE_WINDOW = 1000  # v2.2 registration 3.2: the largest large_deletion.breakpoint_window
EVIDENCE_STAGES = [
    "v1_inputs",
    "bam_header",
    "species",
    "coinfection_reads",
    "read_stats",
    "qc",
    "depth",
    "pileup",
    "assessability",
    "variants",
    "spoligotype_value",
    "evidence_extract",
]
EV_COLS = [
    "pos",
    "ref",
    "alt",
    "alt_reads",
    "ref_reads",
    "alt_fragments",
    "alt_fwd",
    "alt_rev",
    "ref_fwd",
    "ref_rev",
    "strand_p",
    "delta_bq",
    "delta_nm",
]
LINK_COLS = [
    "pos_1",
    "ref_1",
    "alt_1",
    "pos_2",
    "ref_2",
    "alt_2",
    "spanning",
    "lof_absent",
    "alt_fragments_1",
    "vaf_1",
    "vaf_2",
]
_INT = re.compile(r"-?\d+")


def ev_rel(sample: str, kind: str, ext: str = "tsv") -> str:
    return f"12_Evidence/{sample}.{kind}.{ext}"


def archive_rel(sample: str) -> str:
    return f"evidence/{sample}.evidence.tar.gz"


def _num(x: object) -> str:
    return "-" if x is None else repr(x)


def _unnum(text: str) -> int | float | None:
    if text == "-":
        return None
    return int(text) if _INT.fullmatch(text) else float(text)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_bytes_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _tsv(cols: list[str], rows: list[list[str]]) -> str:
    return "\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))


def _fields(path: Path) -> dict[str, str]:
    return {r["field"]: r["value"] for r in _read_tsv(path)}


def _records(path: Path) -> list[Record]:
    with path.open(encoding="utf-8", newline="") as h:
        return [Record.from_row(r) for r in csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)]


def evidence_keys(records: list[Record]) -> list[tuple[int, str, str]]:
    """The (pos, ref, alt) the judgement asks read evidence for: every record and every evidence window."""
    keys = set()
    for r in records:
        keys.add((r.pos, r.ref, r.alt))
        if r.window != "-":
            start, change = r.window.split(":", 1)
            ref_w, alt_w = change.split(">")
            keys.add((int(start), ref_w, alt_w))
    return sorted(keys)


def catalogue_regions(gene_regions: Path) -> list[tuple[int, int]]:
    """Merged 1-based closed intervals of the body and upstream segments of the gma_rdb WHO genes (§92 D7)."""
    from ..variants.genes import GeneModels

    iv = sorted((a, b) for g in GeneModels(gene_regions).genes.values() for a, b, _ in g.intervals())
    merged: list[tuple[int, int]] = []
    for a, b in iv:
        if merged and a <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def regions_text(regions: list[tuple[int, int]]) -> str:
    return "".join(f"{a}\t{b}\n" for a, b in regions)


def inside(regions: list[tuple[int, int]], pos: int, ref: str) -> bool:
    """The affected interval pos..pos+len(ref)-1 overlaps a region."""
    import bisect

    end = pos + max(len(ref), 1) - 1
    i = bisect.bisect_right(regions, (end, float("inf"))) - 1
    while i >= 0:
        a, b = regions[i]
        if b >= pos and a <= end:
            return True
        if b < pos:
            return False
        i -= 1
    return False


def linkage_rows(bam, alleles: list[tuple[int, str, str]], max_distance: int) -> list[list[str]]:
    """Rows of <s>.linkage.tsv: every ordered pair of the sorted alleles at most max_distance apart.
    v2.0.1: one pass over the reads (judge.phase.linkage_table) in place of judge.phase.linkage() per pair
    (v2.0.0); same pairs, order and values (tests/unit/test_linkage_table.py compares both; plan
    docs/plans/V2_0_1_EVIDENCE_LINKAGE_PERF_PLAN_v1.md)."""
    return [
        [str(x[0]), x[1], x[2], str(y[0]), y[1], y[2], *(_num(getattr(lk, c)) for c in LINK_COLS[6:])]
        for x, y, lk in linkage_table(bam, alleles, max_distance)
    ]


def windows_sha256(bed: Path) -> str:
    return _sha256_bytes(bed.read_bytes())


class StoredEvidence:
    """Read evidence and linkage from the evidence layer, in place of the BAM (judge.calls.Judge)."""

    def __init__(self, read_evidence: Path, linkage_table: Path, max_distance: int) -> None:
        self.max_distance = max_distance
        self.ev = {}
        for r in _read_tsv(read_evidence):
            vals = {c: _unnum(r[c]) for c in EV_COLS[3:]}
            self.ev[(int(r["pos"]), r["ref"], r["alt"])] = Evidence(**vals)
        self.link = {}
        for r in _read_tsv(linkage_table):
            k = ((int(r["pos_1"]), r["ref_1"], r["alt_1"]), (int(r["pos_2"]), r["ref_2"], r["alt_2"]))
            self.link[k] = Linkage(**{c: _unnum(r[c]) for c in LINK_COLS[6:]})

    def stored_evidence(self, pos: int, ref: str, alt: str) -> Evidence:
        try:
            return self.ev[(pos, ref, alt)]
        except KeyError:
            raise InputError(f"read evidence of {pos} {ref}>{alt} is not in the evidence layer") from None

    def stored_linkage(self, v1: Var, v2: Var) -> Linkage:
        k = ((v1.pos, v1.ref, v1.alt), (v2.pos, v2.ref, v2.alt))
        if k in self.link:
            return self.link[k]
        if abs(v1.pos - v2.pos) > self.max_distance:  # no read through both sites
            return Linkage(spanning=0, lof_absent=0, alt_fragments_1=0, vaf_1=None, vaf_2=None)
        raise InputError(f"linkage {k} is not in the evidence layer")


def _gate(ctx: RunContext, sample: str | None) -> str | None:
    from ..interpret.judge_stages import _gate as gate

    return gate(ctx, sample)


def marker_depth_argv(bed: Path, bam: Path) -> list:
    """v1: samtools depth -aa -H -o <s>_dup_removed.depth <bam> (whole genome); here the marker positions
    only, without the header line (it holds the BAM path)."""
    return ["samtools", "depth", "-aa", "-b", bed, bam]


class EvidenceExtractStage(Stage):
    """Read-level evidence, linkage, large-deletion window depth and lineage marker pileup from the BAM."""

    name = "evidence_extract"
    # 2: marker depth from the BAM (no v1 depth file; production 1.1.6 deletes it); 3: marker allele counts;
    # 4: read evidence and linkage inside the catalogue gene regions only (§92 D7); 5: v2.2 breakpoint reads
    version = "5"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if ctx.assay != "WGS":
            return "batch mode: WGS only"
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from ..interpret.judge_stages import LDB_FILES, RDB_TABLES, _interp_params
        from ..interpret.stages import _variants_rel

        assert sample is not None
        from ..interpret.coinfection_stages import dr_bam
        bam, bai = dr_bam(ctx, sample)  # v2.1 H1: the MTBC-only BAM of a mixed-infection sample
        rdb, ldb = ctx.extra["bundles"]["gma_rdb"].path, ctx.extra["bundles"]["gma_ldb"].path
        ref = ctx.extra["reference"]
        inputs = {
            "bam": bam,
            "bam_index": bai,
            "variants": ctx.path(_variants_rel(sample)),
            "reference": ref.fasta,
            "reference_fai": ref.fai,
            **{f"rdb_{n}": rdb / n for n in RDB_TABLES},
            **{f"ldb_{n}": ldb / n for n in LDB_FILES},
        }
        params = {
            "interpretation": _interp_params(ctx),
            "linkage_max_distance": LINKAGE_MAX_DISTANCE,
            **ctx.config.subset(["low_depth.mpileup_max_depth", "interpretation.lineage_caller_min_depth",
                                 "large_deletion.min_length", "large_deletion.max_depth"]),
            "breakpoint_evidence_window": BREAKPOINT_EVIDENCE_WINDOW,
        }
        tools = {t: ctx.extra["tool_pins"][t] for t in ("samtools", "bcftools")}
        outputs = {
            k: ev_rel(sample, k)
            for k in (
                "read_evidence",
                "linkage",
                "largedel_depth",
                "breakpoint_reads",
                "lineage_markers",
                "lineage_marker_depth",
                "lineage_marker_ad",
                "evidence_extract",
            )
        }
        return StagePlan(inputs=inputs, params=params, tools=tools, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.evidence_extract"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        records = _records(p.inputs["variants"])
        genome = Genome(p.inputs["reference"])
        regions = catalogue_regions(p.inputs["rdb_regions/gene_regions.tsv"])
        alleles = sorted({(r.pos, r.ref, r.alt) for r in records if inside(regions, r.pos, r.ref)})
        keys = [k for k in evidence_keys(records) if inside(regions, k[0], k[1])]
        d = int(p.params["linkage_max_distance"])
        with pysam.AlignmentFile(str(p.inputs["bam"])) as bam:
            ev_rows = []
            for pos, ref, alt in keys:
                e = evidence(bam, pos, ref, alt, genome)
                ev_rows.append([str(pos), ref, alt, *(_num(getattr(e, c)) for c in EV_COLS[3:])])
            link_rows = linkage_rows(bam, alleles, d)
        exe.write_output("read_evidence", _tsv(EV_COLS, ev_rows))
        exe.write_output("linkage", _tsv(LINK_COLS, link_rows))
        rdb = Rdb.load(p.inputs["rdb_catalogue.tsv"].parent, p.params["interpretation"])
        largedel.windows_bed(rdb, "WGS", work / "windows.bed")
        exe.run_tool(
            largedel.depth_argv(work / "windows.bed", p.inputs["bam"]),
            log_name="depth",
            stdout_output="largedel_depth",
        )
        # v2.2 registration 3.2: the reads that can show a junction near the low-depth regions
        found = largedel.detect(rdb, "WGS", largedel.parse_depth(exe.output_path("largedel_depth")),
                                int(p.params["large_deletion.min_length"]),
                                int(p.params["large_deletion.max_depth"]))
        low = [r for regs in found.values() for r in regs]
        with pysam.AlignmentFile(str(p.inputs["bam"])) as bam:
            bp_reads = bpm.collect(bam, low, BREAKPOINT_EVIDENCE_WINDOW) if low else []
        exe.write_output("breakpoint_reads", _tsv(bpm.READ_COLUMNS, [r.row() for r in bp_reads]))
        bc = ln.Barcode(
            p.inputs["ldb_lineage_markers.tsv"].parent, p.params["interpretation.lineage_caller_min_depth"]
        )
        marker_regions = bc.regions_text()
        (work / "markers.tsv").write_text(marker_regions)
        exe.run_tool(
            ln.mpileup_argv(
                p.params["low_depth.mpileup_max_depth"],
                p.inputs["reference"],
                work / "markers.tsv",
                p.inputs["bam"],
                work / "m.bcf",
            ),
            log_name="mpileup",
        )
        exe.run_tool(ln.call_argv(work / "m.bcf", work / "m.vcf"), log_name="call")
        calls = ln.parse_vcf(work / "m.vcf")
        exe.write_output(
            "lineage_markers", _tsv(["pos", "ref", "alt"], [[str(q), *calls[q]] for q in sorted(calls)])
        )
        # marker depth from the BAM: the v1 depth-file command (samtools depth -aa) at the markers only
        (work / "markers.bed").write_text(
            "".join(f"NC_000962.3\t{q - 1}\t{q}\n" for q in sorted(set(bc.pos)))
        )
        exe.run_tool(
            marker_depth_argv(work / "markers.bed", p.inputs["bam"]),
            log_name="marker_depth",
            stdout_output="lineage_marker_depth",
        )
        # marker allele counts (mixed-lineage note of the lineage stage)
        exe.run_tool(
            ln.marker_ad_argv(p.inputs["reference"], work / "markers.tsv", p.inputs["bam"], work / "ad.bcf"),
            log_name="marker_ad_mpileup",
        )
        exe.run_tool(ln.marker_ad_query_argv(work / "ad.bcf"), log_name="marker_ad_query",
                     stdout_output="lineage_marker_ad")
        fields = {
            "sample_id": exe.sample,
            "records": str(len(records)),
            "evidence_keys": str(len(keys)),
            "linkage_rows": str(len(link_rows)),
            "linkage_max_distance": str(d),
            "largedel_windows_sha256": windows_sha256(work / "windows.bed"),
            "breakpoint_window": str(BREAKPOINT_EVIDENCE_WINDOW),
            "breakpoint_reads": str(len(bp_reads)),
            "lineage_regions_sha256": _sha256_bytes(marker_regions.encode()),
            "catalogue_regions": str(len(regions)),
            "catalogue_regions_sha256": _sha256_bytes(regions_text(regions).encode()),
        }
        exe.write_output(
            "evidence_extract", "field\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items())
        )
        shutil.rmtree(work)


def normalized_path(path: str) -> str:
    """§92 D10: an input path as recorded in EVIDENCE.json: the real path (symbolic links resolved), with
    its case as on the file system (2.2.1: no site-specific mount-name rule)."""
    return os.path.realpath(path)


def _input_record(ctx: RunContext, rec: dict) -> dict:
    path = normalized_path(rec.get("path", ""))
    root = normalized_path(str(ctx.outdir))
    shown = os.path.relpath(path, root) if path.startswith(root + os.sep) else path
    return {"path": shown, "sha256": rec.get("sha256"), "size": rec.get("size")}


# §92 D10: the evidence archive records the engine without the work-tree listing (untracked files, porcelain
# status, dirty flag); the run manifest keeps the full git state.
ENGINE_KEYS_NOT_ARCHIVED = ("git_status_porcelain", "git_untracked", "git_dirty")
# Scheduling-only resource records (§95: stage concurrency limits, set from --jobs and memory) are not
# archived: the archive of a sample must not depend on how many samples ran together (gate (f): chunk
# processes = one process). They stay in resolved_config.json and the run manifest capacity record.
RESOURCE_KEYS_NOT_ARCHIVED = ("stage_limits",)


def archived_resources(resources: dict[str, object]) -> dict[str, object]:
    return {k: resources[k] for k in sorted(resources) if k not in RESOURCE_KEYS_NOT_ARCHIVED}


class EvidencePackStage(Stage):
    """One archive per sample: the evidence stage outputs and EVIDENCE.json."""

    name = "evidence_pack"
    # 2: engine record without the work-tree listing, input paths normalised (§92 D10)
    # 3: scheduling-only resource records not archived (RESOURCE_KEYS_NOT_ARCHIVED; gate (f), §97)
    # 4: v2.2 (GPDB 049-1): the params (settings) of every evidence stage in its EVIDENCE.json record
    version = "4"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return None if ctx.assay == "WGS" else "batch mode: WGS only"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        members: dict[str, Path] = {}
        stages = []
        for st in EVIDENCE_STAGES:
            mp = ctx.stage_manifest_path(st, sample)
            if not mp.is_file():
                stages.append({"stage": st, "status": "not run"})
                continue
            m = json.loads(mp.read_text(encoding="utf-8"))
            stages.append(
                {
                    "stage": st,
                    "version": m.get("stage_version"),
                    "status": m.get("status"),
                    "key": m.get("key"),
                    "reason": m.get("reason"),
                    "tools": m.get("tools", {}),
                    "inputs": {k: _input_record(ctx, v) for k, v in sorted(m.get("inputs", {}).items())},
                    "params": m.get("params", {}),
                }
            )
            if m.get("status") == "completed":
                for o in m.get("outputs", {}).values():
                    members[o["path"]] = ctx.path(o["path"])
        params = {
            "stages": stages,
            "aliases": ctx.row(sample).get("aliases") or "-",
            "engine": {k: v for k, v in sorted(ctx.extra.get("engine_record", {}).items())
                       if k not in ENGINE_KEYS_NOT_ARCHIVED},
            "resources": archived_resources(ctx.config.resources),
        }
        return StagePlan(
            inputs={f"member:{k}": v for k, v in sorted(members.items())},
            params=params,
            tools={},
            outputs={"archive": archive_rel(sample)},
        )

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        data = {k[len("member:") :]: v.read_bytes() for k, v in p.inputs.items()}
        meta = {
            "schema": ARCHIVE_SCHEMA,
            "sample_id": exe.sample,
            "aliases": p.params["aliases"],
            "engine": p.params["engine"],
            "resources": p.params["resources"],
            "stages": p.params["stages"],
            "linkage_max_distance": LINKAGE_MAX_DISTANCE,
            "members": [
                {"path": k, "sha256": _sha256_bytes(v), "size": len(v)} for k, v in sorted(data.items())
            ],
        }
        data["EVIDENCE.json"] = (json.dumps(meta, sort_keys=True, indent=1) + "\n").encode()
        write_bytes_atomic(exe.output_path("archive"), pack(data))


def pack(members: dict[str, bytes]) -> bytes:
    """Deterministic tar.gz: sorted members, mtime 0, owner 0, mode 0644, gzip mtime 0."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name in sorted(members):
            ti = tarfile.TarInfo(name)
            ti.size, ti.mtime, ti.mode, ti.uid, ti.gid, ti.uname, ti.gname = (
                len(members[name]),
                0,
                0o644,
                0,
                0,
                "",
                "",
            )
            tar.addfile(ti, io.BytesIO(members[name]))
    return gzip.compress(buf.getvalue(), compresslevel=6, mtime=0)


def unpack(path: Path) -> dict[str, bytes]:
    out = {}
    with tarfile.open(path, mode="r:gz") as tar:
        for ti in tar.getmembers():
            if not ti.isfile() or ti.name.startswith("/") or ".." in Path(ti.name).parts:
                raise InputError(f"{path}: unexpected archive member {ti.name!r}")
            f = tar.extractfile(ti)
            assert f is not None
            out[ti.name] = f.read()
    return out


class EvidenceUnpackStage(Stage):
    """Interpretation layer: the archive members back at their run folder paths (EVIDENCE.json checked)."""

    name = "evidence_unpack"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        arch = Path(ctx.row(sample).fields["evidence"])
        with tarfile.open(arch, mode="r:gz") as tar:
            names = sorted(ti.name for ti in tar.getmembers())
        outputs = {n: n for n in names if n != "EVIDENCE.json"}
        outputs["EVIDENCE.json"] = ev_rel(sample, "EVIDENCE", "json")
        return StagePlan(inputs={"archive": arch}, params={}, tools={}, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        members = unpack(exe.plan.inputs["archive"])
        meta = json.loads(members["EVIDENCE.json"])
        if meta.get("schema") != ARCHIVE_SCHEMA or meta.get("sample_id") != exe.sample:
            raise InputError(f"{exe.plan.inputs['archive']}: not the evidence archive of {exe.sample}")
        listed = {m["path"]: m["sha256"] for m in meta["members"]}
        found = {k: _sha256_bytes(v) for k, v in members.items() if k != "EVIDENCE.json"}
        if listed != found:
            raise InputError(f"{exe.plan.inputs['archive']}: members differ from EVIDENCE.json")
        for name, data in members.items():
            write_bytes_atomic(exe.output_path(name), data)


def cleanup_rel(sample: str) -> str:
    return f"provenance/cleanup/{sample}.evidence_cleanup.tsv"


class EvidenceCleanupStage(Stage):
    """§92 D5: the archive of the sample is re-read; when its members match EVIDENCE.json and every member
    file in the run folder still has the archived SHA-256, those files (outputs of this run folder's evidence
    stages) are removed and listed (path, size, SHA-256). A failed check removes nothing and fails the stage.
    batch.remove_evidence_folders false keeps the files."""

    name = "evidence_cleanup"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if ctx.assay != "WGS":
            return "batch mode: WGS only"
        if not ctx.config.value("batch.remove_evidence_folders"):
            return "kept (batch.remove_evidence_folders false)"
        return None

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        return StagePlan(inputs={"archive": ctx.path(archive_rel(sample))}, params={}, tools={},
                         outputs={"record": cleanup_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        arch = exe.plan.inputs["archive"]
        members = unpack(arch)
        meta = json.loads(members["EVIDENCE.json"])
        listed = {m["path"]: (m["sha256"], m["size"]) for m in meta["members"]}
        found = {k: _sha256_bytes(v) for k, v in members.items() if k != "EVIDENCE.json"}
        if meta.get("sample_id") != exe.sample or {k: v[0] for k, v in listed.items()} != found:
            raise InputError(
                f"{arch}: archive check failed (members differ from EVIDENCE.json); nothing removed")
        files = []
        for rel, (sha, size) in sorted(listed.items()):
            f = exe.ctx.path(rel)
            if not f.is_file():
                continue
            with f.open("rb") as h:
                if hashlib.sha256(h.read()).hexdigest() != sha:
                    raise InputError(f"{rel}: differs from the archived member; nothing removed")
            files.append((rel, f, size, sha))
        for _rel, f, _size, _sha in files:
            f.unlink()
        exe.write_output(
            "record",
            "path\tsize\tsha256\tstatus\n" + "".join(f"{r}\t{s}\t{h}\tremoved\n" for r, _f, s, h in files),
        )


def archived_samples(outdir: Path, sample_ids: list[str]) -> frozenset[str]:
    """Samples of a batch-evidence run folder whose archive exists and whose run files were removed after the
    archive check (cleanup record present): a resumed run skips them (§92 D5)."""
    return frozenset(
        s for s in sample_ids if (outdir / archive_rel(s)).is_file() and (outdir / cleanup_rel(s)).is_file()
    )


class EvidenceSheetStage(Stage):
    """evidence/EVIDENCE_SHEET.tsv: sample_id, evidence archive, aliases (the interpretation layer sheet)."""

    name = "evidence_sheet"
    version = "1"
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        ids = sorted(ctx.sheet.sample_ids, key=os.fsencode)
        return StagePlan(
            inputs={s: ctx.path(archive_rel(s)) for s in ids},
            params={"aliases": {s: ctx.row(s).get("aliases") or "" for s in ids}},
            tools={},
            outputs={"sheet": "evidence/EVIDENCE_SHEET.tsv"},
        )

    def execute(self, exe: StageExecution) -> None:
        ids = sorted(exe.plan.inputs, key=os.fsencode)
        al = exe.plan.params["aliases"]
        exe.write_output(
            "sheet",
            "sample_id\tevidence\taliases\n" + "".join(f"{s}\t{exe.plan.inputs[s]}\t{al[s]}\n" for s in ids),
        )


def evidence_stages() -> list[Stage]:
    from ..interpret.coinfection_stages import CoinfectionReadsStage
    from ..interpret.provenance_table import BamHeaderStage
    from ..interpret.read_stats import ReadStatsStage
    from ..interpret.stages import (
        AssessabilityStage,
        DepthStage,
        PileupStage,
        QcStage,
        SpeciesStage,
        SpoligotypeValueStage,
        V1InputsStage,
        VariantsStage,
    )

    return [
        V1InputsStage(),
        BamHeaderStage(),
        SpeciesStage(),
        CoinfectionReadsStage(),
        ReadStatsStage(),
        QcStage(),
        DepthStage(),
        PileupStage(),
        AssessabilityStage(),
        VariantsStage(),
        SpoligotypeValueStage(),
        EvidenceExtractStage(),
        EvidencePackStage(),
        EvidenceCleanupStage(),
    ]


def interpretation_stages() -> list[Stage]:
    from ..interpret.judge_stages import JudgementStage, LineageStage

    return [EvidenceUnpackStage(), LineageStage(), JudgementStage()]


def stored_breakpoint_reads(path: Path, extract: Path, window: int) -> list[bpm.ReadRec]:
    """v2.2 registration 3.2: the breakpoint reads of the evidence layer (its distance covers the window)."""
    stored = int(_fields(extract).get("breakpoint_window", "0"))
    if window > stored:
        raise InputError(f"large_deletion.breakpoint_window {window} is wider than the evidence layer's "
                         f"breakpoint reads ({stored} bases): a new evidence layer is needed")
    return [bpm.ReadRec.from_row(r) for r in _read_tsv(path)]


def check_stored(kind: str, actual_sha256: str, extract: Path) -> None:
    """The windows / marker regions of the current gma_rdb / gma_ldb must be those of the evidence layer."""
    want = _fields(extract)[f"{kind}_sha256"]
    if actual_sha256 != want:
        raise InputError(
            f"{kind} of the current release ({actual_sha256[:12]}) differ from the evidence layer "
            f"({want[:12]}): "
            "a new evidence layer is needed"
        )


__all__ = [
    "BATCH",
    "EvidenceExtractStage",
    "EvidencePackStage",
    "EvidenceSheetStage",
    "EvidenceUnpackStage",
    "StoredEvidence",
    "check_stored",
    "evidence_stages",
    "interpretation_stages",
    "pack",
    "unpack",
    "write_text_atomic",
]


# ---------------------------------------------------------------------------------------------------------
# v2.1 (GPDB 045-3, PI 11-29): archives of another evidence engine are refused by batch-interpret.
# Comparison (the evidence layer, not the whole engine): the archive's EVIDENCE.json engine gma_core_version
# has the same major.minor as this engine, and every evidence stage of this engine (EVIDENCE_STAGES) is
# recorded in the archive with this engine's stage version (a stage 'not run' in the archive is skipped; one
# missing is a difference). A git commit alone (documents, interpretation-only changes) does not refuse it.
# ---------------------------------------------------------------------------------------------------------
def evidence_layer_versions() -> dict[str, str]:
    return {st.name: str(st.version) for st in evidence_stages() if st.name in EVIDENCE_STAGES}


def _major_minor(version: str | None) -> str:
    parts = str(version or "").split(".")
    return ".".join(parts[:2]) if len(parts) >= 2 else str(version or "-")


def archive_meta(path: Path) -> dict:
    with tarfile.open(path, mode="r:gz") as tar:
        f = tar.extractfile("EVIDENCE.json")
        if f is None:
            raise InputError(f"{path}: no EVIDENCE.json")
        return json.loads(f.read().decode("utf-8"))


def evidence_engine_differences(meta: dict, core_version: str, current: dict[str, str] | None = None
                                ) -> list[str]:
    """Differences of an archive's evidence layer from this engine ([] = same evidence layer)."""
    current = current or evidence_layer_versions()
    eng = meta.get("engine") or {}
    out = []
    if _major_minor(eng.get("gma_core_version")) != _major_minor(core_version):
        out.append(f"gma_core {eng.get('gma_core_version', '-')} vs {core_version}")
    rec = {s.get("stage"): s for s in meta.get("stages") or []}
    for name, version in sorted(current.items()):
        r = rec.get(name)
        if r is None:
            out.append(f"{name} missing")
        elif r.get("status") != "not run" and str(r.get("version")) != version:
            out.append(f"{name} {r.get('version')} vs {version}")
    return out


def evidence_engine_text(meta: dict) -> str:
    eng = meta.get("engine") or {}
    commit = str(eng.get("git_commit") or "-")[:12]
    return f"evidence engine {eng.get('gma_core_version', '-')} {commit}"


# ---------------------------------------------------------------------------------------------------------
# v2.2 (GPDB 049-1, PI 12-04 morning addition 2): batch-interpret compares the settings of the evidence layer
# (EVIDENCE.json stage params, evidence_pack 4) with its own settings. A stage param whose dotted name is a
# setting of the resolved configuration (scheduling settings left out) is compared as its JSON value; the
# other params are engine constants, covered by the stage version (045-3). Only the settings an evidence stage
# used are compared, so an interpretation-only setting (for example the v2.2 rule keys) may differ.
# ---------------------------------------------------------------------------------------------------------
def _flat(params: dict, prefix: str = ""):
    for k, v in params.items():
        if isinstance(v, dict):
            yield from _flat(v, f"{prefix}{k}.")
        else:
            yield f"{prefix}{k}", v


def _canon(value: object) -> str:
    return json.dumps(value, sort_keys=True)


def settings_values(config) -> dict[str, str]:
    """The settings of a resolved configuration as JSON texts, without the scheduling settings."""
    from ..config import SCHEDULING_PARAMETERS

    return {k: _canon(json.loads(json.dumps(p.value, default=str))) for k, p in config.params.items()
            if k not in SCHEDULING_PARAMETERS}


def evidence_settings_differences(meta: dict, values: dict[str, str]) -> tuple[int, list[str]]:
    """(settings compared, differences) of an archive's evidence stages against values (settings_values).
    A completed stage without recorded params (an archive before evidence_pack 4) is a difference."""
    compared: set[str] = set()
    out = []
    for rec in meta.get("stages") or []:
        if rec.get("status") != "completed":
            continue
        if "params" not in rec:
            out.append(f"{rec.get('stage')}: settings not recorded (evidence_pack before 4)")
            continue
        for key, value in sorted(_flat(rec.get("params") or {})):
            if key not in values:
                continue
            compared.add(key)
            if _canon(value) != values[key]:
                out.append(f"{rec.get('stage')}: {key} evidence {_canon(value)} "
                           f"vs interpretation {values[key]}")
    return len(compared), out
