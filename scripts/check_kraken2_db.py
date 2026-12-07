#!/usr/bin/env python3
"""Check a Kraken2/Bracken database folder against the engine pin (distribution plan v1, decision C).

The Kraken2 databases are not in the distribution package; a site gets them itself and checks the folder
with this script before installing or running the engine. It applies the engine's rule
(gma_core.resources.verify_kraken2_db, DECISIONS §82) without importing the engine: the folder holds
exactly the pinned files (no missing, no unpinned file), each with the pinned size and SHA-256. Every file
is hashed (hash.k2d of K2_DB_standard_251015 is about 101 GB: minutes), unless --size-only.
Reads pins.toml with tomllib only (Python >= 3.11); runs no program of an environment.
Output: one TSV row per file on stdout (name, size, pinned size, sha256, pinned sha256, status) and a
summary line on stderr. Exit 0 = every file matches, 1 = a difference, 2 = usage or pin error.
Usage:
    python3 -B scripts/check_kraken2_db.py DB_FOLDER [--database NAME] [--pins PINS_TOML] [--size-only]
NAME defaults to the folder name (K2_DB_standard_251015 or species_v1).
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import tomllib
from pathlib import Path

PINS = Path(__file__).resolve().parents[1] / "packages/gma_core/src/gma_core/resources/pins.toml"
HEAD = ("name", "size", "pinned_size", "sha256", "pinned_sha256", "status")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder", type=Path, help="the database folder (its files, not a parent folder)")
    ap.add_argument("--database", help="pinned database name (default: the folder name)")
    ap.add_argument("--pins", type=Path, default=PINS, help="engine pins.toml (default: this repository's)")
    ap.add_argument("--size-only", action="store_true", help="check names and sizes, no SHA-256")
    a = ap.parse_args(argv)
    name = a.database or a.folder.name
    try:
        dbs = tomllib.loads(a.pins.read_text(encoding="utf-8")).get("kraken2_db", {})
    except (OSError, tomllib.TOMLDecodeError) as exc:
        print(f"ERROR: pins {a.pins}: {exc}", file=sys.stderr)
        return 2
    if name not in dbs:
        print(
            f"ERROR: no pinned Kraken2 database {name!r} in {a.pins} (pinned: {sorted(dbs)})", file=sys.stderr
        )
        return 2
    if not a.folder.is_dir():
        print(f"ERROR: {a.folder} is not a folder", file=sys.stderr)
        return 2
    pinned = {f["name"]: f for f in dbs[name]["files"]}
    present = {p.name for p in a.folder.iterdir()}
    rows, bad = [], 0
    for fname in sorted(pinned.keys() | present):
        pin = pinned.get(fname)
        path = a.folder / fname
        if pin is None:
            rows.append(
                (fname, str(path.stat().st_size) if path.is_file() else "-", "-", "-", "-", "not pinned")
            )
            bad += 1
            continue
        if not path.is_file():
            rows.append((fname, "-", str(pin["size"]), "-", pin["sha256"], "missing"))
            bad += 1
            continue
        size = path.stat().st_size
        digest = "-" if a.size_only or size != pin["size"] else sha256(path)
        if size != pin["size"]:
            status = "size differs"
        elif a.size_only:
            status = "size ok (not hashed)"
        else:
            status = "ok" if digest == pin["sha256"] else "sha256 differs"
        bad += not status.startswith(("ok", "size ok"))
        rows.append((fname, str(size), str(pin["size"]), digest, pin["sha256"], status))
        print(f"{fname}: {status}", file=sys.stderr, flush=True)
    sys.stdout.write("\t".join(HEAD) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    print(
        f"{name}: {len(pinned)} pinned files, {len(rows) - bad} match, {bad} differ"
        f"{' (sizes only)' if a.size_only else ''} -> {'OK' if not bad else 'DIFFERS'}",
        file=sys.stderr,
    )
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
