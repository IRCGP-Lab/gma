"""Preflight checks: Python, tools and versions, resource hashes, output folder.

Output-folder rule (DECISIONS §21, §78 draft): if the output folder exists and
is not empty, the command fails unless --resume is given; with --resume the
folder must hold a GMA run manifest of the same assay.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from .errors import GmaError, OutputDirError, PreflightError
from .resources import Bundle, Pins, verify_all, verify_all_references, verify_all_taxid_lists

# tool -> (argv, regex with one group for the reported version)
TOOL_PROBES: dict[str, tuple[list[str], str]] = {
    "bwa": (["bwa"], r"Version: ([0-9][^\s-]*)"),
    "samtools": (["samtools", "--version"], r"^samtools (\S+)"),
    "bcftools": (["bcftools", "--version"], r"^bcftools (\S+)"),
    "tabix": (["tabix", "--version"], r"^tabix \(htslib\) (\S+)"),
    "bgzip": (["bgzip", "--version"], r"^bgzip \(htslib\) (\S+)"),
    "snpEff": (["snpEff", "-version"], r"^SnpEff\s+(\S+)"),
    "kraken2": (["kraken2", "--version"], r"^Kraken version (\S+)"),
    "bracken": (["bracken", "-v"], r"^Bracken v(\S+)"),
    "cutadapt": (["cutadapt", "--version"], r"^(\S+)"),
    "fastqc": (["fastqc", "--version"], r"^FastQC v(\S+)"),
    "bedtools": (["bedtools", "--version"], r"^bedtools v(\S+)"),
    "seqkit": (["seqkit", "version"], r"^seqkit v(\S+)"),
    "minimap2": (["minimap2", "--version"], r"^(\S+)"),
    "blastn": (["blastn", "-version"], r"^blastn: ([0-9.]+)"),
    "skesa": (["skesa", "--version"], r"SKESA (\S+)"),
    "skani": (["skani", "--version"], r"^skani (\S+)"),
}


@dataclass
class Check:
    name: str
    ok: bool
    detail: str
    warn: bool = False  # ok with a warning (v2.1: v1_filtered_fastq when the stop is not certain)

    def line(self) -> str:
        return f"{'FAIL' if not self.ok else 'WARN' if self.warn else 'PASS'}\t{self.name}\t{self.detail}"


def probe_tool(name: str) -> str:
    """Return the version string a tool reports. Raises PreflightError."""
    if name not in TOOL_PROBES:
        raise PreflightError(f"no version probe for tool {name}")
    argv, pattern = TOOL_PROBES[name]
    exe = shutil.which(argv[0])
    if exe is None:
        raise PreflightError(f"{name}: not found on PATH")
    try:
        # The probe output is parsed; some tools (bwa) exit non-zero when printing usage.
        proc = subprocess.run([exe, *argv[1:]], capture_output=True, text=True, timeout=120,
                              check=False)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise PreflightError(f"{name}: cannot run version probe: {exc}") from exc
    match = re.search(pattern, proc.stdout + "\n" + proc.stderr, flags=re.MULTILINE)
    if not match:
        raise PreflightError(f"{name}: version not found in probe output")
    return match.group(1)


def check_tools(tools: Sequence[str], pins: Pins) -> list[Check]:
    checks = []
    for tool in tools:
        expected = pins.tools.get(tool)
        if expected is None:
            checks.append(Check(f"tool:{tool}", False, "no pinned version"))
            continue
        try:
            found = probe_tool(tool)
        except PreflightError as exc:
            checks.append(Check(f"tool:{tool}", False, str(exc)))
            continue
        path = shutil.which(TOOL_PROBES[tool][0][0])
        checks.append(Check(f"tool:{tool}", found == expected,
                            f"found {found}, expected {expected} ({path})"))
    return checks


def check_python() -> Check:
    ok = sys.version_info[:2] >= (3, 12)
    return Check("python", ok, f"{sys.version.split()[0]} ({sys.executable})")


def check_outdir(outdir: Path, resume: bool, assay: str) -> Check:
    try:
        validate_outdir(outdir, resume, assay)
    except OutputDirError as exc:
        return Check("output_folder", False, str(exc))
    state = "absent" if not outdir.exists() else (
        "empty" if not any(outdir.iterdir()) else
        "resume" if resume else "existing run: continued when its settings and inputs are the same")
    return Check("output_folder", True, f"{outdir} ({state})")


def validate_outdir(outdir: Path, resume: bool, assay: str) -> None:
    """The preflight command's check. v2.0.1 (§97, gma_core.outdir): an existing GMA run of the assay
    continues when its settings and inputs are the same, or with --resume; --restart moves it aside. The run
    decides at its start; here only the folder kind and the assay are checked."""
    if not outdir.exists():
        return
    if not outdir.is_dir():
        raise OutputDirError(f"output path exists and is not a directory: {outdir}")
    if not any(outdir.iterdir()):
        return
    manifest = outdir / "provenance" / "run_manifest.json"
    if not manifest.is_file():
        if not resume:
            raise OutputDirError(
                f"output folder exists and is not empty: {outdir} (not a GMA output folder; use a new "
                "folder)")
        raise OutputDirError(
            f"--resume: {outdir} is not a GMA output folder (no provenance/run_manifest.json)")
    try:
        previous = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise OutputDirError(f"cannot read {manifest}: {exc}") from exc
    if previous.get("assay") != assay:
        raise OutputDirError(
            f"{outdir} holds a {previous.get('assay')} run, not {assay}")


def check_resources(root: Path, pins: Pins) -> tuple[list[Check], dict[str, Bundle]]:
    try:
        bundles = verify_all(root, pins)
    except GmaError as exc:
        return [Check("resources", False, str(exc))], {}
    checks = [Check(f"resource:{name}", True,
                    f"{b.pin.version} MANIFEST sha256 {b.pin.manifest_sha256} ({b.path})")
              for name, b in bundles.items()]
    try:
        lists = verify_all_taxid_lists(root, pins)
    except GmaError as exc:
        return [*checks, Check("resources:mtbc_taxids", False, str(exc))], bundles
    checks += [Check(f"resource:mtbc_taxids:{name}", True,
                     f"{len(t.taxids)} taxids sha256 {t.sha256} ({t.path})")
               for name, t in lists.items()]
    try:
        refs = verify_all_references(root, pins)
    except GmaError as exc:
        return [*checks, Check("resources:reference", False, str(exc))], bundles
    checks += [Check(f"resource:reference:{name}", True, f"sha256 {r.pin.sha256} ({r.fasta})")
               for name, r in refs.items()]
    return checks, bundles


def report(checks: Sequence[Check]) -> str:
    return "\n".join(c.line() for c in checks) + "\n"


def raise_on_failure(checks: Sequence[Check]) -> None:
    failed = [c for c in checks if not c.ok]
    if failed:
        raise PreflightError("preflight failed: " + "; ".join(f"{c.name}: {c.detail}" for c in failed))
