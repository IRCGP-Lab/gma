#!/usr/bin/env python3
"""Environment lock table of a conda environment from its conda-meta records (TASK terminal 2 step 12, 6-4;
§92): one row per package with name, version, build, channel, subdir and the SHA-256 of the package archive
(conda's own record of the channel value). No program of the environment is run.
Usage: python3 -B build_env_lock.py ENV_PREFIX OUT.tsv"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HEADER = "name\tversion\tbuild\tchannel\tsubdir\tsha256\tfile\n"


def channel_name(channel: str, subdir: str) -> str:
    """'https://conda.anaconda.org/bioconda/linux-64' -> 'bioconda'."""
    parts = [p for p in channel.rstrip("/").split("/") if p]
    if parts and parts[-1] == subdir:
        parts = parts[:-1]
    return parts[-1] if parts else "-"


def main() -> int:
    prefix, out = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for f in sorted((prefix / "conda-meta").glob("*.json")):
        d = json.loads(f.read_text(encoding="utf-8"))
        subdir = d.get("subdir") or "-"
        channel = channel_name(d.get("channel") or "", subdir)
        rows.append([d["name"], d["version"], d["build"], channel, subdir, d.get("sha256") or "-",
                     d.get("fn") or "-"])
    rows.sort()
    missing = [r[0] for r in rows if r[5] == "-"]
    out.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")
    print(f"{len(rows)} packages; without SHA-256: {len(missing)} {missing[:5]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
