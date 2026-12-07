"""Common command-line interface. The wrappers (gmawgs, gmahyb, gmaamp) call main().

Commands:
    <assay> run         FASTQ to report (upstream stages and interpretation; also --from-bam)
    <assay> interpret   v2 interpretation of existing v1 outputs (fast path)
    <assay> preflight   tools and versions, resource hashes, output folder, sample sheet
    <assay> config show resolved configuration with defaults and sources
    <assay> version     engine identity (also: <assay> --version)
"""

from __future__ import annotations

import argparse
import logging
import sys
import tarfile
import tomllib
from collections.abc import Sequence
from importlib import resources as importlib_resources
from pathlib import Path
from types import ModuleType
from typing import Any

import gma_core

from . import capacity, interpret, preflight
from .config import (
    MODE_KEY,
    ResolvedConfig,
    load_rdb_parameters,
    render_table,
    resolve_config,
)
from .errors import AssayPackError, ConfigError, GmaError, InputError, ResourceError
from .provenance import EngineIdentity, RunManifest, utc_now
from .resources import (
    VERIFY_HASH_LIMIT_BYTES,
    Bundle,
    assay_pack_required,
    environment_prefix,
    kraken2_db_for,
    load_pins,
    resources_root,
    taxid_list_for,
    verified_assay_pack,
    verify_all,
    verify_all_references,
    verify_assay_pack,
    verify_environment,
    verify_upstream_files,
)
from .resources.taxonomy import TaxidList
from .runner import RunContext, run_pipeline, write_text_atomic, write_timing
from .samplesheet import read_sample_sheet

LOG = logging.getLogger("gma")
DEFAULT_BATCH = "GenoMycAnalyzer"


def load_profile(wrapper: ModuleType) -> dict[str, Any]:
    raw = importlib_resources.files(wrapper.__name__).joinpath("profile.toml").read_bytes()
    try:
        profile = tomllib.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise ConfigError(f"{wrapper.__name__} profile.toml is invalid: {exc}") from exc
    assay = profile.get("assay", {})
    if assay.get("name") not in ("WGS", "Hyb", "Amp") or not assay.get("command"):
        raise ConfigError(f"{wrapper.__name__} profile.toml: [assay] name/command missing")
    return profile


def _add_config_options(p: argparse.ArgumentParser) -> None:
    p.add_argument("--config", type=Path, help="user configuration file (TOML)")
    p.add_argument("--set", dest="set_items", action="append", default=[], metavar="KEY=VALUE",
                   help="set one parameter (repeatable); see 'config show' for keys")
    p.add_argument("--threads", help="threads per sample, or 'auto' (default auto: "
                                     "min(16, thread cap / jobs), at least 1)")
    p.add_argument("--jobs", help="samples in parallel (default 1)")
    p.add_argument("--mode", help="interpretation mode: whov3 (default) or whov3_tbp_lit")
    p.add_argument("--ani-max-concurrent", dest="ani_max_concurrent",
                   help="WGS species ANI stages at a time (= run.ani_max_parallel; default 0 = automatic: "
                        "--jobs, at most memory budget / 16 GB; order only, results unchanged)")
    p.add_argument("--resources", help="resource root holding the pinned DB bundles "
                                       "(default: $GMA_V2_RESOURCES)")


def build_parser(profile: dict[str, Any]) -> argparse.ArgumentParser:
    prog = profile["assay"]["command"]
    parser = argparse.ArgumentParser(
        prog=prog, description=f"GMA v2 {profile['assay']['name']} ({gma_core.BUILD_STATUS})")
    parser.add_argument("--version", action="store_true", help="print the engine identity")
    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    for name, helptext in (("run", "FASTQ to report (upstream stages in the v1 layout, then interpretation)"),
                           ("interpret", "v2 interpretation of existing v1 outputs")):
        p = sub.add_parser(name, help=helptext)
        p.add_argument("--samplesheet", type=Path, required=True,
                       help="run: sample_id, fastq_r1, fastq_r2 (--from-bam: sample_id, bam, v1_output_dir "
                            "[, bai, v1_sample_name]); interpret: sample_id, v1_output_dir [, v1_sample_name]"
                       if name == "run" else None)
        p.add_argument("--outdir", type=Path, required=True)
        p.add_argument("--batch", default=DEFAULT_BATCH,
                       help=f"batch name used in output file names (default {DEFAULT_BATCH})")
        p.add_argument("--resume", action="store_true",
                       help="continue in an existing output folder even when its settings or inputs differ "
                            "(stages whose key changed run again); without an option an existing run "
                            "continues only when its settings and inputs are the same")
        p.add_argument("--restart", action="store_true",
                       help="move an existing output folder of a GMA run aside (<outdir>.prev_<UTC time>; "
                            "nothing is removed) and start again")
        if name == "run":
            p.add_argument("--from-bam", action="store_true",
                           help="start from a given BAM: no trimming, FastQC, Kraken2, alignment or spike-in "
                                "(their v1 files are read from v1_output_dir); QC and calls from the BAM")
            p.add_argument("--keep-intermediates", choices=("audit", "minimal", "all"), default="audit",
                           help="intermediate files after a successful run: audit (default) "
                                "removes filtered FASTQ, FastQC zip, Kraken2 read output; minimal also the "
                                "BAM; all keeps them. Removed files: provenance/cleanup/run_cleanup.tsv")
        _add_config_options(p)

    batch_sheet_help = "batch sheet: sample_id, v1_output_dir [, v1_sample_name, bam, bai, aliases, status]"
    for name, helptext, sheet_help in (
            ("batch-evidence", "batch mode (WGS): evidence layer, one archive per sample", batch_sheet_help),
            ("batch-interpret", "batch mode (WGS): interpretation layer from the evidence archives",
             "evidence sheet: sample_id, evidence [, aliases] (evidence/EVIDENCE_SHEET.tsv)"),
            ("batch-run", "batch mode (WGS): the sheet in chunks, one process per chunk (evidence then "
                          "interpretation), batch tables merged in sample ID order",
             batch_sheet_help)):
        p = sub.add_parser(name, help=helptext)
        p.add_argument("--samplesheet", type=Path, required=True, help=sheet_help)
        p.add_argument("--outdir", type=Path, required=name == "batch-interpret",
                       help="output folder (not needed with --dry-run)")
        p.add_argument("--batch", default=DEFAULT_BATCH,
                       help=f"batch name used in output file names (default {DEFAULT_BATCH})")
        p.add_argument("--resume", action="store_true",
                       help="continue in an existing output folder even when its settings or inputs differ "
                            "(stages whose key changed run again); without an option an existing run "
                            "continues only when its settings and inputs are the same")
        p.add_argument("--restart", action="store_true",
                       help="move an existing output folder of a GMA run aside (<outdir>.prev_<UTC time>; "
                            "nothing is removed) and start again")
        p.add_argument("--exclusion-dir", type=Path, required=True,
                       help="exclusion list folder (SHA256SUMS and the files it names)")
        p.add_argument("--exclusion-list-version", "--exclusion-manifest-sha256",
                       dest="exclusion_list_version", required=True,
                       help="exclusion list version = SHA-256 of its SHA256SUMS; a different value stops "
                            "the run")
        p.add_argument("--hold-sheet", type=Path, action="append", required=True,
                       help="hold sheet (sample_id [, aliases, v1_output_dir, bam, bai]); its samples are "
                            "refused (repeat for several sheets)")
        p.add_argument("--hold-sheet-sha256", action="append", required=True,
                       help="SHA-256 of each --hold-sheet (same order); a different value stops the run")
        if name == "batch-interpret":
            p.add_argument("--accept-other-engine-evidence", action="store_true",
                           help="development only, not for production or TB-GPDB batch runs: interpret "
                                "archives of another evidence engine (refused by default, GPDB 045-3); "
                                "whenever given, recorded in <batch>.provenance.tsv (Evidence_engine_check, "
                                "every row)")
            p.add_argument("--accept-evidence-settings-differences", action="store_true",
                           help="development only, not for production or TB-GPDB batch runs: interpret "
                                "archives whose evidence stages used other settings than this run (refused "
                                "by default, GPDB 049-1); whenever given, recorded in <batch>.provenance.tsv "
                                "(Evidence_settings_check, every row)")
        if name != "batch-interpret":
            p.add_argument("--upstream-sheet", type=Path,
                           help="upstream sheet: sample_id, upstream_server, upstream_samtools_version, "
                                "upstream_source (joined by sample_id)")
            p.add_argument("--upstream-sheet-sha256", help="SHA-256 of --upstream-sheet")
            p.add_argument("--dry-run", action="store_true",
                           help="check the sheet only (format, exclusion list, hold sheets, upstream join, "
                                "paths by lstat, the v1 Kraken2 / Bracken and FastQC inputs by folder "
                                "listing); no sample is processed and no output folder is made")
            p.add_argument("--dry-run-workers", type=int, default=32,
                           help="with --dry-run: parallel file-system checks (default 32; I/O only)")
            p.add_argument("--dry-run-out", type=Path,
                           help="with --dry-run: folder for failed_rows.tsv, passed_rows.tsv (sheet format) "
                                "and failed_reasons.tsv")
        if name == "batch-run":
            p.add_argument("--chunks", type=int, default=1,
                           help="chunk processes (each with --jobs samples in parallel and --threads per "
                                "sample; chunks x jobs x threads within the thread cap)")
        _add_config_options(p)

    p = sub.add_parser("preflight", help="check tools, resources, sample sheet and output folder")
    p.add_argument("--for", dest="for_command", choices=("interpret", "run"), default="interpret")
    p.add_argument("--from-bam", action="store_true",
                   help="with --for run: the sheet is a run --from-bam sheet (sample_id, bam, v1_output_dir)")
    p.add_argument("--samplesheet", type=Path)
    p.add_argument("--outdir", type=Path)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--full-hash", action="store_true",
                   help="hash every file of the Kraken2 database copy (run), including hash.k2d")
    _add_config_options(p)

    p = sub.add_parser("config", help="configuration commands")
    csub = p.add_subparsers(dest="config_command", metavar="SUBCOMMAND", required=True)
    show = csub.add_parser("show", help="print the resolved configuration")
    show.add_argument("--json", action="store_true", help="print the resolved JSON")
    _add_config_options(show)

    sub.add_parser("version", help="print the engine identity")

    p = sub.add_parser("report", help="write one HTML report per sample from a finished run folder (v2.2; "
                                      "reads the outputs only, changes no decision file)")
    p.add_argument("--outdir", type=Path, required=True, help="the finished run folder")
    p.add_argument("--batch", help="batch name (default: the one <batch>.gDST_summary.tsv in --outdir)")
    p.add_argument("--sample", action="append", help="sample to report (repeat; default: every sample)")
    p.add_argument("--report-dir", type=Path, help="folder for the reports (default: <outdir>/13_Report)")
    p.add_argument("--format", choices=("both", "html", "pdf"), default="both",
                   help="report files: <sample>.report.html and/or <sample>.report.pdf (default both)")
    return parser


def cmd_report(args: argparse.Namespace, profile: dict[str, Any]) -> int:
    from .report.content import RunOutputs
    from .report.html import sample_html, write_html
    from .report.pdf import isolated_fonts, write_pdf

    run = RunOutputs.load(args.outdir, args.batch)
    if run.assay != profile["assay"]["name"]:
        other = run.assay.lower() if run.assay else "?"
        raise ConfigError(f"{args.outdir} is a {run.assay or '?'} run folder, not "
                          f"{profile['assay']['name']}; use gma{other} report")
    samples = args.sample or list(run.summary)
    unknown = [s for s in samples if s not in run.summary]
    if unknown:
        raise InputError(f"{args.outdir}: not in the summary table: {', '.join(unknown)}")
    dest = args.report_dir or Path(args.outdir) / "13_Report"
    version = f"gma-core {gma_core.__version__}"
    with isolated_fonts():  # PDF: the package fonts only (report.pdf)
        for s in samples:
            html = sample_html(run, s, version)
            if args.format in ("both", "html"):
                write_html(run, s, dest / f"{s}.report.html", version, html)
            if args.format in ("both", "pdf"):
                write_pdf(html, dest / f"{s}.report.pdf")
    print(f"{len(samples)} report(s) in {dest} ({args.format})")
    return 0


def _threads_option(value: str | None) -> str | None:
    """--threads: a number, or 'auto' (= run.threads 0, chosen at start)."""
    if value is not None and value.strip().lower() == "auto":
        return "0"
    return value


def _resolve(args: argparse.Namespace, profile: dict[str, Any]
             ) -> tuple[ResolvedConfig, dict[str, Bundle], TaxidList]:
    root = resources_root(args.resources)
    pins = load_pins()
    bundles = verify_all(root, pins)
    rdb = bundles["gma_rdb"]
    rdb_params = load_rdb_parameters(rdb.file("rules/interpretation_params.tsv"),
                                     f"{rdb.pin.name}_{rdb.pin.version}")
    config = resolve_config(
        assay=profile["assay"]["name"], profile=profile, rdb_parameters=rdb_params,
        config_file=args.config, cli_set=args.set_items,
        cli_options={"run.threads": _threads_option(args.threads), "run.jobs": args.jobs, MODE_KEY: args.mode,
                     "run.ani_max_parallel": getattr(args, "ani_max_concurrent", None)},
        resources={name: b.record() for name, b in bundles.items()},
    )
    taxids = taxid_list_for(root, config.value("species.kraken2_db"),
                            config.value("species.mtbc_root_taxid"), pins)
    config.resources["mtbc_taxids"] = taxids.record()
    pack = verified_assay_pack()
    if pack is not None and assay_pack_required(profile["assay"]["name"], pins):
        config.resources["assay_pack"] = {"version": pack.pin.version, "directory": pack.pin.directory,
                                          "manifest_sha256": pack.pin.manifest_sha256}
    return config, bundles, taxids


# commands that analyse samples: Hyb and Amp need the assay pack before anything else (2.2.1); the batch
# commands are WGS only (cmd_batch refuses Hyb and Amp first), so they need no pack
ANALYSIS_COMMANDS = ("interpret", "run")


def _require_assay_pack(args: argparse.Namespace, profile: dict[str, Any]) -> None:
    """Hyb and Amp: the assay pack in the resources root, checked against its pin before the sample sheet, the
    output folder or any stage (missing: AssayPackError, exit 10; different: ResourceError, exit 4)."""
    pins = load_pins()
    if assay_pack_required(profile["assay"]["name"], pins):
        verify_assay_pack(resources_root(args.resources), pins)


def competitive_alignment_used(config: ResolvedConfig) -> bool:
    """Whether the stage coinfection_reads can run: H1 option 2 (coinfection.mtbc_only_reads with the H1
    rule or coinfection.competitive_min_ntm_fraction), or the H1 tier from the competitive alignment (PI
    11-30; species.coinfection_tier_basis competitive_ratio, whatever coinfection.mtbc_only_reads). Checks the
    tier settings before any stage runs."""
    from .interpret.species import TIER_COMPETITIVE
    rule = bool(config.value("species.coinfection_rule"))
    tier = rule and config.value("species.coinfection_tier_basis") == TIER_COMPETITIVE
    if tier:
        trace = config.value("coinfection.trace_min_ratio")
        mixed = config.value("coinfection.mixed_min_ratio")
        if not 0 < trace <= mixed:
            raise ConfigError("species.coinfection_tier_basis competitive_ratio needs 0 < "
                              f"coinfection.trace_min_ratio ({trace!r}) <= coinfection.mixed_min_ratio "
                              f"({mixed!r})")
    return tier or bool(config.value("coinfection.mtbc_only_reads") and (
        rule or config.value("coinfection.competitive_min_ntm_fraction") > 0))


def _coinfection_panel(config: ResolvedConfig, sdb_path: Path) -> None:
    """v2.1 H1 option 2: the gma_sdb genome chosen per coinfection.ntm_reference_species (checked before any
    stage runs; recorded in the run manifest, PI 11-29 pm 3 1a)."""
    from .species import competitive as cp
    try:
        refs = cp.panel_references(Path(sdb_path), list(config.value("coinfection.ntm_reference_species")))
    except ValueError as exc:
        raise ConfigError(str(exc)) from exc
    config.resources["coinfection_panel"] = {
        "selection_rule": cp.SELECTION_RULE,
        "references": [{"species": r.species, "ref_id": r.ref_id, "subspecies": r.subspecies or "-",
                        "genome_sha256": r.sha256} for r in refs]}


def species_resources(root: Path, pins: Any, config: ResolvedConfig, assay: str) -> dict[str, Any]:
    """gma_sdb (pinned release) and, for the WGS second round, the first Kraken2 database copy and its
    Mycobacteriaceae subtree (§89). No pin: the species stages do not apply."""
    from .resources.taxonomy import read_taxo_k2d, subtree
    from .species.sdb import load_sdb
    from .species.wgs import FAMILY_TAXID
    pin = pins.species_db.get("gma_sdb")
    if pin is None:
        config.resources["gma_sdb"] = {"version": "not pinned"}
        return {"species_db": None}
    competitive = competitive_alignment_used(config)
    if not config.value("species.enabled"):  # module off: the release is not read (§91: rc1 no longer loads)
        if competitive:  # v2.1 H1 option 2: the NTM genomes of the competitive alignment
            sdb = load_sdb(root / pin.directory, manifest_sha256=pin.manifest_sha256)
            config.resources["gma_sdb"] = {**sdb.record(), "source_commit": pin.source_commit,
                                           "use": "coinfection genomes only (species.enabled false)"}
            _coinfection_panel(config, sdb.path)
            return {"species_db": None, "coinfection_sdb": sdb}
        config.resources["gma_sdb"] = {"version": f"{pin.version} pinned, not read (species.enabled false)"}
        return {"species_db": None}
    from .species.call import margin_value
    margin_value(config.value("species.ani_species_margin_pp"))  # checked before any stage runs
    sdb = load_sdb(root / pin.directory, manifest_sha256=pin.manifest_sha256)
    if sdb.version != pin.version:
        raise ResourceError(f"gma_sdb BUILD_INFO version {sdb.version} differs from the pin {pin.version}")
    config.resources["gma_sdb"] = {**sdb.record(), "source_commit": pin.source_commit}
    if competitive:
        _coinfection_panel(config, sdb.path)
    extra: dict[str, Any] = {"species_db": sdb}
    if assay == "WGS":
        db = kraken2_db_for(root, config.value("species.kraken2_db"), pins)
        extra["first_kraken_db"] = db.path
        extra["first_kraken_db_record"] = db.record()
        extra["family_taxids"] = frozenset(str(n.taxid) for n in subtree(read_taxo_k2d(db.path / "taxo.k2d"),
                                                                       FAMILY_TAXID))
    return extra


def _tools_for(profile: dict[str, Any], command: str) -> list[str]:
    return list(profile.get("commands", {}).get(command, {}).get("tools", []))


def _setup_logging(log_file: Path | None) -> None:
    LOG.setLevel(logging.INFO)
    for handler in list(LOG.handlers):
        LOG.removeHandler(handler)
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    stream = logging.StreamHandler(sys.stderr)
    stream.setFormatter(fmt)
    LOG.addHandler(stream)
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(fmt)
        LOG.addHandler(fh)
    LOG.propagate = False


def cmd_config_show(args: argparse.Namespace, profile: dict[str, Any]) -> int:
    config, _, _ = _resolve(args, profile)
    sys.stdout.write(config.to_json() if args.json else render_table(config))
    return 0


def _check_spotyping(pins: Any, configured: str) -> preflight.Check:
    """preflight --for run (WGS, Hyb): the pinned SpoTyping environment where run will look for it."""
    try:
        where, origin = environment_prefix("spotyping", pins, configured)
        prefix = verify_environment("spotyping", pins, where)
    except GmaError as exc:
        return preflight.Check("environment:spotyping", False, str(exc))
    env = pins.environments["spotyping"]
    return preflight.Check("environment:spotyping", True,
                           f"SpoTyping {env.version}, lock {env.lock_sha256[:12]} ({prefix}; from {origin})")


def cmd_preflight(args: argparse.Namespace, profile: dict[str, Any]) -> int:
    assay = profile["assay"]["name"]
    pins = load_pins()
    checks = [preflight.check_python()]
    checks += preflight.check_tools(_tools_for(profile, args.for_command), pins)
    pack_missing: AssayPackError | None = None
    try:
        root = resources_root(args.resources)
        res_checks, _ = preflight.check_resources(root, pins)
        checks += res_checks
        if assay_pack_required(assay, pins):
            try:
                pack = verify_assay_pack(root, pins)
                checks.append(preflight.Check("resource:assay_pack", True,
                                              f"{pack.pin.version} ({pack.path})"))
            except AssayPackError as exc:
                pack_missing = exc
                checks.append(preflight.Check("resource:assay_pack", False, str(exc).replace("\n", " ")))
            except GmaError as exc:
                checks.append(preflight.Check("resource:assay_pack", False, str(exc)))
    except GmaError as exc:
        checks.append(preflight.Check("resources", False, str(exc)))
    try:
        config, _, _ = _resolve(args, profile)
        sizes = None
        if args.for_command == "run":
            db = kraken2_db_for(resources_root(args.resources), config.value("species.kraken2_db"),
                                pins, hash_limit_bytes=None if args.full_hash else
                                VERIFY_HASH_LIMIT_BYTES)
            checks.append(preflight.Check(f"resource:kraken2_db:{db.pin.database}", True,
                                          f"{len(db.pin.files)} files; hashed {len(db.hashed)}, "
                                          f"size-checked only {len(db.size_only)} ({db.path})"))
            sizes = {f.name: f.size for f in db.pin.files}
            if assay != "Amp" and not args.from_bam:
                checks.append(_check_spotyping(pins, config.value("run.spotyping_prefix")))
        plan = capacity.plan_capacity(config, capacity.host_snapshot(), sizes)
        rec = plan.record()
        checks.append(preflight.Check("capacity", True, (
            f"jobs {rec['jobs']} x threads {rec['threads_per_sample']} = {rec['threads_total']} "
            f"<= cap {rec['thread_cap']} ({rec['thread_cap_source']}); stage limits "
            + ", ".join(f"{k} {v}" for k, v in rec["stage_limits"].items())
            + ("; " + "; ".join(rec["notes"]) if rec["notes"] else ""))))
        if args.outdir is not None:
            free = capacity.check_free_disk(args.outdir, config.value("run.min_free_disk_gb"))
            checks.append(preflight.Check("free_disk", True, f"{free / capacity.GB:.1f} GB free"))
    except GmaError as exc:
        checks.append(preflight.Check("capacity", False, str(exc)))
    if args.outdir is not None:
        checks.append(preflight.check_outdir(args.outdir, args.resume, assay))
    if args.samplesheet is not None:
        try:
            kind = "run_bam" if args.for_command == "run" and args.from_bam else args.for_command
            sheet = read_sample_sheet(args.samplesheet, kind)
            detail = f"{len(sheet.rows)} samples ({args.samplesheet})"
            if args.for_command == "interpret" or kind == "run_bam":
                missing = [r.sample_id for r in sheet.rows if not r.path("v1_output_dir").is_dir()]
                if missing:
                    raise ConfigError(f"v1_output_dir missing for: {', '.join(missing[:10])}")
            checks.append(preflight.Check("samplesheet", True, detail))
            if kind in ("interpret", "run_bam"):
                fq = filtered_fastq_check(sheet, assay, _resolve(args, profile)[0])
                if fq is not None:
                    checks.append(fq)
        except GmaError as exc:
            checks.append(preflight.Check("samplesheet", False, str(exc)))
    sys.stdout.write(preflight.report(checks))
    if pack_missing is not None:
        raise pack_missing
    preflight.raise_on_failure(checks)
    return 0


def filtered_fastq_check(sheet: Any, assay: str, config: ResolvedConfig) -> preflight.Check | None:
    """v2.1 (PI 11-30 pm 5, item 5): interpret and run --from-bam read the v1 filtered reads
    (2_Filtered_Fastq/<v1 name>_Filtered_R1/R2.fastq.gz) in the species stages (panels: every sample; WGS: the
    second round) and in the H1 tier alignment of a candidate without a v1 BAM; without them those stages
    stop.
    preflight tells it beforehand: FAIL when the stop is certain (Hyb, Amp with the species module), else
    WARN.
    v2.2 registration 3.6: with upstream.filtered_fastq_fallback refilter or bam the missing reads are
    replaced (stage filtered_fastq); FAIL when a sample lacks what the replacement reads (raw reads or the
    v1 BAM)."""
    from .interpret.species import TIER_COMPETITIVE
    from .interpret.v1files import V1Layout
    species = bool(config.value("species.enabled"))
    tier = bool(config.value("species.coinfection_rule")) and \
        config.value("species.coinfection_tier_basis") == TIER_COMPETITIVE
    if not species and not tier:
        return None
    missing = []
    for row in sheet.rows:
        layout = V1Layout.from_row(row)
        base = layout.root / "2_Filtered_Fastq"
        if not all((base / f"{layout.v1_name}_Filtered_R{i}.fastq.gz").is_file() for i in (1, 2)):
            missing.append(row.sample_id)
    if not missing:
        return preflight.Check("v1_filtered_fastq", True, f"{len(sheet.rows)} samples with 2_Filtered_Fastq")
    fallback = str(config.value("upstream.filtered_fastq_fallback"))
    prefix = ""
    if fallback != "none":  # v2.2 registration 3.6: the stage filtered_fastq replaces the missing reads
        from .interpret.filtered_fastq import has_raw_reads
        rows = {r.sample_id: r for r in sheet.rows}
        if fallback == "bam":  # PI 12-04 morning 2: bam only for samples with a v1 BAM (FAIL before start)
            lacking = [s for s in missing if not V1Layout.from_row(rows[s]).aligned_bam()[0].is_file()]
            if lacking:
                return preflight.Check("v1_filtered_fastq", False,
                                       f"upstream.filtered_fastq_fallback bam: {len(lacking)} samples "
                                       f"without the v1 BAM ({', '.join(lacking[:10])})")
        else:  # refilter: samples without raw reads in the sheet keep the v2.1 behaviour (below)
            lacking = [s for s in missing if not has_raw_reads(rows[s])]
        if not lacking:
            return preflight.Check("v1_filtered_fastq", True,
                                   f"{len(missing)} samples without the v1 2_Filtered_Fastq reads: replaced "
                                   f"by upstream.filtered_fastq_fallback {fallback}")
        prefix = (f"upstream.filtered_fastq_fallback refilter: {len(missing) - len(lacking)} samples "
                  "replaced, not replaced (no raw reads in the sheet columns fastq_r1 and fastq_r2): ")
        missing = lacking
    certain = species and assay in ("Hyb", "Amp")
    why = ("the species stages stop for them (panels: every sample)" if certain else
           "the WGS second-round species stages and the H1 tier alignment of a candidate without a v1 BAM "
           "stop for a sample when they apply")
    return preflight.Check("v1_filtered_fastq", not certain,
                           f"{prefix}{len(missing)} samples without the v1 2_Filtered_Fastq reads "
                           f"({', '.join(missing[:10])}): {why}", warn=not certain)


def filtered_fastq_start_check(sheet: Any, assay: str, config: ResolvedConfig) -> preflight.Check | None:
    """v2.2 registration 3.6 (PI 12-04 morning 2): with upstream.filtered_fastq_fallback refilter or bam the
    FAIL of filtered_fastq_check stops the run before the start: bam and a sample without its v1 filtered
    reads and without a v1 BAM; refilter and a sample without its v1 reads and without raw reads in the sheet
    whose reads a stage certainly reads (panels with the species module). none keeps v2.1 (the preflight
    command reports it; the stages stop)."""
    if str(config.value("upstream.filtered_fastq_fallback")) == "none":
        return None
    check = filtered_fastq_check(sheet, assay, config)
    return check if check is not None and not check.ok else None


def cmd_interpret(args: argparse.Namespace, profile: dict[str, Any], identity: EngineIdentity,
                  argv: Sequence[str], *, command: str = "interpret", sheet_kind: str = "interpret",
                  stages: list | None = None, batch_stages: list | None = None,
                  extra: dict[str, Any] | None = None, sheet_check: Any = None) -> int:
    """interpret, and the two layers of the batch mode (cmd_batch: other stages, sheet kind and checks)."""
    assay = profile["assay"]["name"]
    identity.check_tracked_changes()  # §91: development and evaluation runs from a committed engine
    start = utc_now()
    config, bundles, taxids = _resolve(args, profile)
    if command != "run" and config.params["species.bracken_threshold"].is_non_default():
        raise ConfigError(
            "species.bracken_threshold applies where Bracken runs (run command); interpret reads "
            "existing v1 Bracken output made with the default value")
    from .variants.recall import CALL_KEYS
    changed = [k for k in CALL_KEYS if config.params[k].is_non_default()]
    if command != "run" and changed:  # v2.0.1, §92 D4
        raise ConfigError(
            f"{', '.join(changed)}: the calling-block thresholds apply to the run command; {command} reads "
            "v1 VCFs made with the v1 values")
    from .judge.option_d import structure_error
    err = structure_error(config.value("f13_option_d.r_min_dp"), config.value("f13_option_d.absence_min_dp"))
    if err:
        raise ConfigError(err)
    if config.value("f13_option_d.enabled") and assay == "Amp":
        raise ConfigError(
            "f13_option_d is not available for Amp (Amp uses rule B+ with the LoF gene supplement on "
            "the primer-trimmed depth; option D for Amp needs real Amp data)")
    pins = load_pins()
    references = verify_all_references(resources_root(args.resources), pins)
    if len(references) != 1:
        raise ConfigError(f"expected one pinned reference, found {len(references)}")
    reference = next(iter(references.values()))
    config.resources["reference"] = {"name": reference.pin.name, "sha256": reference.pin.sha256}
    species_extra = species_resources(resources_root(args.resources), pins, config, assay)
    sheet = read_sample_sheet(args.samplesheet, sheet_kind)
    if sheet_check is not None:  # batch mode: exclusion list and hold sheets, before any output (§91)
        sheet_check(sheet, config)
    kraken_sizes = None
    if command == "run":
        sheet, run_extra, kraken_sizes = _run_setup(args, config, pins, sheet)
        extra = {**(extra or {}), **run_extra}
    # output folder (§97, v2.0.1): new, continue (same settings and inputs, or --resume), restart, or stop
    from . import outdir as od
    current = od.identity(command, assay, args.batch, sheet.path, config, identity.fingerprint)
    decision = od.decide(args.outdir.absolute(), resume=args.resume, restart=getattr(args, "restart", False),
                         current=current)
    args.resume = decision.resume
    if extra is None:
        extra = {}
    if args.resume and command == "run":  # files removed by the intermediate-file policy count as present
        from .upstream import CLEANUP_REL, read_cleanup_record

        extra["policy_deleted"] = read_cleanup_record(args.outdir.absolute() / CLEANUP_REL)
    if args.resume and command == "batch-evidence":  # archived and cleaned samples are skipped (§92 D5)
        from .batch import evidence as be

        extra["archived_samples"] = be.archived_samples(args.outdir.absolute(), sheet.sample_ids)
    checks = [preflight.check_python()]
    tool_names = _tools_for(profile, "interpret")
    if command == "run":
        tool_names = sorted(set(tool_names) | set(_tools_for(profile, "run")))
    checks += preflight.check_tools(tool_names, load_pins())
    checks.append(preflight.Check("output_folder", decision.ok, decision.message))
    if command == "interpret" or (command == "run" and getattr(args, "from_bam", False)):
        fq_check = filtered_fastq_start_check(sheet, assay, config)  # v2.2 3.6 (PI 12-04 morning 2)
        if fq_check is not None:
            checks.append(fq_check)
    preflight.raise_on_failure(checks)
    if not args.batch or "/" in args.batch:
        raise ConfigError(f"invalid --batch name: {args.batch!r}")
    # Resource check (DECISIONS §82); interpret runs no Kraken2 (run: the database sizes)
    plan = capacity.plan_capacity(config, capacity.host_snapshot(), kraken_sizes)
    capacity.check_free_disk(args.outdir, config.value("run.min_free_disk_gb"))
    # the effective stage limits (e.g. run.ani_max_parallel 0 = automatic) in resolved_config.json (§95 R1)
    config.resources["stage_limits"] = dict(sorted(plan.stage_limits.items()))

    outdir = args.outdir.absolute()
    moved = od.move_aside(outdir) if decision.mode == "restart" else None  # nothing is removed
    outdir.mkdir(parents=True, exist_ok=True)
    stamp = start.replace(":", "").replace("-", "").replace(".", "_")
    _setup_logging(outdir / "logs" / f"run_{stamp}.log")
    LOG.info("%s", identity.describe())
    for line in identity.git.get("status_porcelain") or []:
        LOG.info("git status: %s", line)
    LOG.info("output folder: %s", decision.message)
    if moved is not None:
        LOG.info("--restart: the earlier results were moved to %s", moved)
    for line in decision.differences:
        LOG.warning("--resume with a difference: %s", line)
    write_text_atomic(outdir / "provenance" / "resolved_config.json", config.to_json())
    write_text_atomic(outdir / "provenance" / "runs" / f"{stamp}.resolved_config.json",
                      config.to_json())
    manifest = RunManifest(
        outdir=outdir, command=command, assay=assay, argv=list(argv), engine=identity,
        config=config, samplesheet=sheet.path, batch=args.batch,
        unimplemented_columns=interpret.unimplemented_columns(assay), start_utc=start,
        not_applicable_columns=_not_applicable_columns(config, species_extra, extra, assay),
        capacity=plan.record(),
    )
    manifest.write()
    ctx = RunContext(outdir=outdir, assay=assay, config=config, sheet=sheet, resume=args.resume,
                     engine_tools=identity.stage_tools(),
                     extra={"batch": args.batch, "bundles": bundles, "mtbc_taxids": taxids,
                            "mtbc_taxids_set": taxids.taxids,
                            "reference": reference, "tool_pins": pins.tools, **species_extra,
                            "engine_commit": identity.git.get("commit"),
                            "engine_dirty": bool(identity.git.get("dirty")), **(extra or {})},
                     limiter=capacity.StageLimiter(plan.stage_limits),
                     timing=[] if config.value("timing.enabled") else None)
    try:
        manifest.results = run_pipeline(ctx, stages or interpret.sample_stages(),
                                        interpret.batch_stages() if batch_stages is None else batch_stages,
                                        jobs=config.value("run.jobs"))
    except GmaError as exc:
        manifest.results = getattr(exc, "results", manifest.results)
        manifest.finish("failed", f"{type(exc).__name__}: {exc}")
        if ctx.timing is not None:
            write_timing(outdir, ctx.timing, stamp)
        raise
    if manifest.capacity is not None:  # largest number of stages that ran together per class (§95 R1)
        manifest.capacity["stage_peak"] = dict(sorted(ctx.limiter.peak.items()))
    manifest.finish("completed")
    if ctx.timing is not None:
        write_timing(outdir, ctx.timing, stamp)
    LOG.info("completed: %s", outdir)
    return 0


def _not_applicable_columns(config: ResolvedConfig, species_extra: dict[str, Any],
                            extra: dict[str, Any] | None, assay: str) -> dict[str, list[str]]:
    """Summary columns written as N/A by the run's settings or entry (§96 C: recorded in run_manifest.json).
    v2.2 item 24 (PI 12-03 night): the read_stats values that a v1 output folder cannot give; the reason of
    every N/A value of a sample is in 5_QC/<s>.read_stats.tsv (na_reasons)."""
    from .interpret import read_stats as rs
    from .interpret.stages import SPECIES_COLUMNS

    extra = extra or {}
    out: dict[str, list[str]] = {}
    if extra.get("evidence_mode") or not config.value("species.enabled"):
        out["species module off (species.enabled false, or batch mode)"] = list(
            SPECIES_COLUMNS)
    elif species_extra.get("species_db") is None:
        out["no gma_sdb pinned"] = list(SPECIES_COLUMNS)
    if not extra.get("upstream_run") or extra.get("upstream_from_bam"):
        out[rs.NO_RAW_READS] = ["Q30_bases_rate_raw"]
        if assay == "WGS":
            out[rs.WGS_NO_KREPORT_RUN] = ["Classified_rate"]
    return out


# PI 12-04 am 2: text of Evidence_settings_check when --accept-evidence-settings-differences was given and
# the settings were the same (a difference already reads "settings differ, accepted (development): ...")
ACCEPT_SETTINGS_GIVEN = "development option --accept-evidence-settings-differences given"
# PI 12-04 am decision 2: the same for Evidence_engine_check when --accept-other-engine-evidence was given and
# the archive is of the same evidence layer (another engine already reads "other evidence engine accepted
# (development): ...")
ACCEPT_ENGINE_GIVEN = "development option --accept-other-engine-evidence given"


def _evidence_engine_check(args: argparse.Namespace, identity: EngineIdentity, profile: dict[str, Any]
                           ) -> tuple[dict[str, str], dict[str, str]] | int:
    """GPDB 045-3 (v2.1): archives of another evidence layer are refused (batch.evidence comparison). v2.2
    (GPDB 049-1): archives whose evidence stages used settings different from this run's settings are refused
    too (batch.evidence settings comparison). With any refused archive (and no --accept-other-engine-evidence
    / --accept-evidence-settings-differences) nothing is interpreted: failed_rows.tsv, passed_rows.tsv (sheet
    format) and failed_reasons.tsv go to <outdir>.evidence_check/ and the exit code is 3 (as the dry run,
    L20). Returns (sample -> engine check text, sample -> settings check text) for the provenance table."""
    from .batch import evidence as be
    from .batch.chunks import DRY_RUN_MISSING_EXIT, _sheet_text

    sheet = read_sample_sheet(args.samplesheet, "evidence")
    current = be.evidence_layer_versions()
    config, _, _ = _resolve(args, profile)
    values = be.settings_values(config)
    accept_engine = bool(getattr(args, "accept_other_engine_evidence", False))
    accept_settings = bool(getattr(args, "accept_evidence_settings_differences", False))
    if accept_engine:
        print("WARNING: --accept-other-engine-evidence is a development option, not for production or "
              "TB-GPDB batch runs; it is recorded in the provenance table (Evidence_engine_check)",
              file=sys.stderr)
    if accept_settings:
        print("WARNING: --accept-evidence-settings-differences is a development option, not for production "
              "or TB-GPDB batch runs; it is recorded in the provenance table (Evidence_settings_check)",
              file=sys.stderr)
    out: dict[str, str] = {}
    settings: dict[str, str] = {}
    reasons: dict[str, str] = {}
    n_engine = n_settings = 0
    for row in sheet.rows:
        sdiff: list[str] = []
        try:
            meta = be.archive_meta(Path(row.fields["evidence"]))
            diff = be.evidence_engine_differences(meta, identity.core_version, current)
            why = f"{be.evidence_engine_text(meta)}: {'; '.join(diff)}" if diff else ""
            compared, sdiff = be.evidence_settings_differences(meta, values)
        except (OSError, KeyError, ValueError, tarfile.TarError, InputError) as exc:
            why = f"archive unreadable: {exc}"
            compared = 0
        parts = []
        if why:
            n_engine += 1
            why = why.replace("\t", " ").replace("\n", " ")
            out[row.sample_id] = f"other evidence engine accepted (development): {why}"
            if not accept_engine:
                parts.append(why)
        else:
            out[row.sample_id] = "same evidence layer"
            if accept_engine:  # PI 12-04 am decision 2: the development option is recorded whenever given
                out[row.sample_id] += f"; {ACCEPT_ENGINE_GIVEN}"
        if sdiff:
            n_settings += 1
            stext = "; ".join(sdiff).replace("\t", " ").replace("\n", " ")
            settings[row.sample_id] = f"settings differ, accepted (development): {stext}"
            if not accept_settings:
                parts.append(f"evidence settings differ from this interpretation: {stext}")
        else:
            settings[row.sample_id] = f"same settings ({compared} compared)" if compared or not why else "-"
            if accept_settings:  # PI 12-04 am 2: the development option is recorded whenever it is given
                base = settings[row.sample_id]
                settings[row.sample_id] = (f"{base if base != '-' else 'settings not compared'}; "
                                           f"{ACCEPT_SETTINGS_GIVEN}")
        if parts:
            reasons[row.sample_id] = " | ".join(parts)
    if reasons:
        folder = Path(f"{args.outdir.absolute()}.evidence_check")
        folder.mkdir(parents=True, exist_ok=True)
        failed = [r for r in sheet.rows if r.sample_id in reasons]
        passed = [r for r in sheet.rows if r.sample_id not in reasons]
        write_text_atomic(folder / "failed_rows.tsv", _sheet_text(sheet.columns, failed))
        write_text_atomic(folder / "passed_rows.tsv", _sheet_text(sheet.columns, passed))
        write_text_atomic(folder / "failed_reasons.tsv", "sample_id\treasons\n" + "".join(
            f"{sid}\t{why}\n" for sid, why in sorted(reasons.items())))
        print(f"ERROR: {len(reasons)} evidence archive(s) refused ({n_engine} of another evidence engine or "
              f"unreadable, {n_settings} with evidence settings different from this interpretation); nothing "
              f"interpreted. Sheets in {folder} (failed_rows.tsv, passed_rows.tsv, failed_reasons.tsv); "
              "make the evidence again with this engine and these settings (--accept-other-engine-evidence, "
              "--accept-evidence-settings-differences: development only)",
              file=sys.stderr)
        return DRY_RUN_MISSING_EXIT
    return out, settings


def cmd_batch(args: argparse.Namespace, profile: dict[str, Any], identity: EngineIdentity,
              argv: Sequence[str]) -> int:
    """Batch reinterpretation mode (§91, §92; WGS, TB-GPDB): batch-evidence = evidence layer and archives;
    batch-interpret = interpretation layer from the archives (no BAM, no v1 folder); batch-run = both, the
    sheet in chunk processes, batch tables merged. The gma_sdb species second round is off (species.enabled
    false). The exclusion list, the hold sheets and the upstream sheet are checked first; --dry-run stops
    there (and checks the sheet paths by lstat)."""
    from .batch import evidence as be
    from .batch.exclusion import check_sheet, load_exclusion, load_hold
    from .batch.upstream import check_upstream, load_upstream
    if profile["assay"]["name"] != "WGS":
        raise ConfigError("the batch mode is WGS only (TB-GPDB)")
    if any(s.split("=", 1)[0].strip() == "species.enabled" for s in args.set_items):
        raise ConfigError("species.enabled is fixed to false in the batch mode (no gma_sdb second round)")
    args.set_items = [*args.set_items, "species.enabled=false"]
    excl = load_exclusion(args.exclusion_dir, args.exclusion_list_version)
    hold = load_hold(args.hold_sheet, args.hold_sheet_sha256)
    up = None
    if getattr(args, "upstream_sheet", None) is not None:
        if not args.upstream_sheet_sha256:
            raise ConfigError("--upstream-sheet needs --upstream-sheet-sha256")
        up = load_upstream(args.upstream_sheet, args.upstream_sheet_sha256)
    extra: dict[str, Any] = {}

    def sheet_check(sheet: Any, config: ResolvedConfig) -> None:
        check_sheet(sheet, excl, hold)
        config.resources["exclusion_list"] = excl.record()
        config.resources["hold_sheets"] = hold.record()
        if up is not None:
            check_upstream(sheet, up)
            config.resources["upstream_sheet"] = up.record()
            extra["upstream_sheet"] = {s: up.values(s) for s in sheet.sample_ids}
        # a continued batch-evidence run skips the archived samples (cmd_interpret, after the folder decision)

    if getattr(args, "dry_run", False):
        from .batch.chunks import dry_run
        return dry_run(args, excl, hold, up)
    if args.outdir is None:
        raise ConfigError(f"{args.command} needs --outdir (only --dry-run runs without one)")
    if args.command == "batch-run":
        from .batch.chunks import run_chunks
        return run_chunks(args, profile, identity, argv, excl, hold, up)
    if args.command == "batch-evidence":
        extra["engine_record"] = identity.record()
        return cmd_interpret(args, profile, identity, argv, command=args.command, sheet_kind="batch",
                             stages=be.evidence_stages(), batch_stages=[be.EvidenceSheetStage()],
                             extra=extra, sheet_check=sheet_check)
    extra["evidence_mode"] = True
    checked = _evidence_engine_check(args, identity, profile)
    if isinstance(checked, int):
        return checked
    extra["evidence_engine_check"], extra["evidence_settings_check"] = checked
    return cmd_interpret(args, profile, identity, argv, command=args.command, sheet_kind="evidence",
                         stages=be.interpretation_stages(), extra=extra, sheet_check=sheet_check)


UPSTREAM_FILES = {  # pinned upstream data files per assay (pins.toml [upstream.*])
    "WGS": ["bwa_index_amb", "bwa_index_ann", "bwa_index_bwt", "bwa_index_pac", "bwa_index_sa"],
}
UPSTREAM_FILES["Hyb"] = [*UPSTREAM_FILES["WGS"], "spikein_fasta", "spikein_bed_hyb",
                         *(f"spikein_index_{e}" for e in ("amb", "ann", "bwt", "pac", "sa"))]
UPSTREAM_FILES["Amp"] = [*UPSTREAM_FILES["WGS"], "spikein_fasta", "spikein_bed_amp", "amp_v1_bed",
                         *(f"spikein_index_{e}" for e in ("amb", "ann", "bwt", "pac", "sa"))]


def _run_setup(args: argparse.Namespace, config: ResolvedConfig, pins: Any, sheet: Any
               ) -> tuple[Any, dict[str, Any], dict[str, int] | None]:
    """run: the sheet as a v1-layout sheet of the run folder, the pinned upstream files, the Kraken2
    database (not with --from-bam) and the stage context values of the upstream stages."""
    import dataclasses

    from .interpret.provenance_table import UPSTREAM_V2
    from .samplesheet import SampleRow

    root = resources_root(args.resources)
    outdir = str(args.outdir.absolute())
    assay = args.assay_name
    from_bam = bool(args.from_bam)
    rows = []
    for r in sheet.rows:  # inputs checked before any output is made
        for col in ("bam", "bai") if from_bam else ("fastq_r1", "fastq_r2"):
            if r.get(col) and not Path(r.fields[col]).is_file():
                raise InputError(f"{r.sample_id}: {col} not found: {r.fields[col]}")
        if from_bam and not Path(r.fields["v1_output_dir"]).is_dir():
            raise InputError(f"{r.sample_id}: v1_output_dir not found: {r.fields['v1_output_dir']}")
        fields = dict(r.fields)
        if from_bam:
            # QC files and final VCF of this run; the other v1 files from v1_output_dir
            fields["v2_upstream_dir"] = outdir
        else:
            fields["v1_output_dir"] = outdir  # the run folder in the v1 layout (sample name = sample_id)
        rows.append(SampleRow(sample_id=r.sample_id, fields=fields, line=r.line))
    sheet = dataclasses.replace(sheet, rows=tuple(rows))
    extra: dict[str, Any] = {
        "upstream_run": True, "upstream_from_bam": from_bam, "keep_intermediates": args.keep_intermediates,
        "upstream": UPSTREAM_V2 if not from_bam else f"{UPSTREAM_V2} (from BAM)",
        "engine_version": gma_core.__version__,
    }
    config.resources["run_entry"] = {"from_bam": from_bam, "keep_intermediates": args.keep_intermediates}
    sizes = None
    if assay != "Amp" and not from_bam:  # SpoTyping (§96 A, D11): the pinned environment, checked here
        env = pins.environments["spotyping"]
        where, origin = environment_prefix("spotyping", pins, config.value("run.spotyping_prefix"))
        prefix = verify_environment("spotyping", pins, where)
        extra["spotyping"] = {"prefix": str(prefix), "version": env.version, "lock_sha256": env.lock_sha256}
        config.resources["spotyping_env"] = {"version": env.version, "lock_sha256": env.lock_sha256,
                                             "prefix": str(prefix), "prefix_from": origin}
    extra["upstream_files"] = verify_upstream_files(root, UPSTREAM_FILES[assay], pins)
    config.resources["upstream_files"] = {n: pins.upstream[n].sha256 for n in UPSTREAM_FILES[assay]}
    if not from_bam:
        db = kraken2_db_for(root, config.value("species.kraken2_db"), pins)
        config.resources["kraken2_db"] = db.record()
        extra["kraken2_db"] = db
        sizes = {f.name: f.size for f in db.pin.files}
    return sheet, extra, sizes


def main(argv: Sequence[str] | None, wrapper: ModuleType) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    try:
        profile = load_profile(wrapper)
        parser = build_parser(profile)
        args = parser.parse_args(argv)
        identity = EngineIdentity.collect(gma_core, wrapper)
        if args.version or args.command == "version":
            print(f"{identity.describe()}; assay {profile['assay']['name']}")
            return 0
        if args.command is None:
            parser.print_help()
            return 2
        if args.command == "config":
            return cmd_config_show(args, profile)
        if args.command == "preflight":
            return cmd_preflight(args, profile)
        if args.command == "report":
            return cmd_report(args, profile)
        if args.command in ANALYSIS_COMMANDS:
            _require_assay_pack(args, profile)
        if args.command == "interpret":
            return cmd_interpret(args, profile, identity, [profile["assay"]["command"], *argv])
        if args.command == "run":
            args.assay_name = profile["assay"]["name"]
            from .interpret import run_batch_stages, run_sample_stages
            return cmd_interpret(args, profile, identity, [profile["assay"]["command"], *argv], command="run",
                                 sheet_kind="run_bam" if args.from_bam else "run",
                                 stages=run_sample_stages(args.from_bam), batch_stages=run_batch_stages())
        if args.command in ("batch-evidence", "batch-interpret", "batch-run"):
            return cmd_batch(args, profile, identity, [profile["assay"]["command"], *argv])
        parser.error(f"unknown command {args.command}")
    except GmaError as exc:
        print(f"ERROR ({type(exc).__name__}): {exc}", file=sys.stderr)
        return exc.exit_code
    return 2
