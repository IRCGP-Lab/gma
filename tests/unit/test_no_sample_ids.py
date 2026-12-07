"""No sample identifiers in repository files (TASK A-4; CLAUDE.md).

Scans every tracked file and every untracked file that git would add.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
from pathlib import Path

# Built from parts so that this file does not match itself.
_ACC = "|".join([
    "SAM" + r"(?:N|EA|D)\d{5,}",            # BioSample
    r"[SED]R" + r"[RSXP]\d{6,}",            # SRA/ENA/DDBJ run, sample, experiment, study
    "PRJ" + r"(?:NA|EB|DB)\d{4,}",          # BioProject
])
_OWN = "|".join([r"\bTB" + r"47\b", r"\bRRCG" + r"-\d{2,}", r"\bM" + r"11\b"])  # own fixture names
PATTERN = re.compile(rf"(?:{_ACC}|{_OWN})")

# Third-party files shipped unchanged that carry public accessions of their own (not GMA samples), pinned by
# SHA-256 and by the exact matches: a changed file or another match is reported as usual.
# igv.js 3.8.10 (v2.2 read viewer, PI 2026-12-02 question 3) has a built-in table of public Hi-C file URLs
# with two SRA run accessions.
VENDOR_EXEMPT = {
    "packages/gma_core/src/gma_core/report/assets/vendor/igv-3.8.10.min.js": (
        "87b991ae2a720978172e269dd5127c495e56df5af31144dff19c83124e2f5744",
        {"S" "RR1791297", "S" "RR1791299"},
    ),
}


def repo_files(repo: Path) -> list[Path]:
    out = subprocess.run(["git", "-C", str(repo), "ls-files", "--cached", "--others",
                          "--exclude-standard", "-z"], capture_output=True, check=True).stdout
    return [repo / p for p in out.decode().split("\0") if p and (repo / p).is_file()]


def test_no_sample_identifiers_in_repository(repo_root: Path) -> None:
    hits = []
    for path in repo_files(repo_root):
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            text = path.read_bytes().decode("latin-1")
        rel = path.relative_to(repo_root).as_posix()
        pin, allowed = VENDOR_EXEMPT.get(rel, (None, set()))
        pinned = pin is not None and hashlib.sha256(path.read_bytes()).hexdigest() == pin
        for match in PATTERN.finditer(text):
            if pinned and match.group(0) in allowed:
                continue
            hits.append(f"{rel}: {match.group(0)}")
    assert hits == []


def test_pattern_detects_examples() -> None:
    for example in ("SAM" "N03647100", "SAM" "EA104138892", "E" "RR2759505", "S" "RR1234567",
                    "D" "RR000001", "TB" "47", "PRJ" "NA282721"):
        assert PATTERN.search(example), example
    assert not PATTERN.search("NC_000962.3 rpoB SAMPLE_1 ERRORS")
