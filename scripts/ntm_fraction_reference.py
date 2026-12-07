#!/usr/bin/env python3
"""Reference computation of the v2.2 registration 3.11 NTM fraction (GPDB 054-1, definition draft 3),
standard library only.

The same reading and arithmetic as the engine (gma_core.interpret.v1files.parse_bracken,
interpret.species.ntm_fraction_text and ntm_at_or_above), written out so that another program can
reproduce it:

    file      the v1 Bracken species file <v1 name>.S.braken, read as UTF-8 text with universal newlines
              (LF, CR LF and CR all end a line), split into lines at line ends; one empty last line is
              dropped
    header    exactly the 7 names name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads,
              new_est_reads, fraction_total_reads, tab-separated, in this order (other order or names:
              input error)
    rows      every data row is checked, also rows that are not summed: exactly 7 tab-separated fields;
              name not empty; taxonomy_id, kraken_assigned_reads, added_reads and new_est_reads digits;
              fraction_total_reads a finite number from 0 to 1 (any defect: input error, nothing is
              computed)
    NTM rows  rows whose taxonomy_id is in the Mycobacteriaceae list and not in the MTBC list (both
              lists: column taxid of the pinned files)
    units     each NTM row's fraction_total_reads text read exactly as a decimal and multiplied by
              100,000; the product must be an integer (0.01996 -> 1996, 0.020000 -> 2000; 0.019996 is an
              input error), summed as integers (PI 12-03 night decision 26 B); nothing is recomputed from
              reads, no binary double sum
    rule      the rule applies when units >= threshold x 100000 (0.02 -> 2000; equal counts as at or
              above)

Without an S.braken file (v1 Bracken failed) the fraction is not determined and the rule does not apply.

Usage: python3 ntm_fraction_reference.py <S.braken> <mycobacteriaceae list> <MTBC list> [threshold]
Prints field/value lines: ntm_rows, ntm_fraction (6 decimals), ntm_fraction_exact (5 decimals),
ntm_fraction_units, at_or_above. Exit 0; 3 on an input error (as the engine's input errors); 2 on usage.
"""

from __future__ import annotations

import math
import sys
from decimal import Decimal, InvalidOperation

SCALE = 100000
HEADER = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads", "added_reads", "new_est_reads",
          "fraction_total_reads"]


class InputErrorRef(Exception):
    """A defect of an input file (the engine stops with exit code 3)."""


def read_lines(path: str) -> list[str]:
    with open(path, encoding="utf-8") as h:  # universal newlines, as pathlib.Path.read_text in the engine
        lines = h.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def taxids(path: str) -> set[str]:
    lines = read_lines(path)
    if not lines or lines[0].split("\t")[0] != "taxid":
        raise InputErrorRef(f"{path}: expected a header starting with 'taxid'")
    return {line.split("\t")[0] for line in lines[1:] if line}


def bracken_rows(path: str) -> list[tuple[int, str, str]]:
    """(line number, taxonomy_id, fraction_total_reads text) of every data row, after the engine's checks."""
    lines = read_lines(path)
    if not lines:
        raise InputErrorRef(f"malformed Bracken output (empty file): {path}")
    if lines[0].split("\t") != HEADER:
        raise InputErrorRef(f"malformed Bracken output (unexpected header): {path}")
    rows = []
    for lineno, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != len(HEADER):
            raise InputErrorRef(f"malformed Bracken output ({len(cells)} fields): {path}:{lineno}")
        name, taxid, _lvl, assigned, added, new_est, frac_text = cells
        if not name or not all(x.isdigit() for x in (taxid, assigned, added, new_est)):
            raise InputErrorRef(f"malformed Bracken output (field values): {path}:{lineno}")
        try:
            frac = float(frac_text)
        except ValueError:
            raise InputErrorRef(f"malformed Bracken output (fraction): {path}:{lineno}") from None
        if not math.isfinite(frac) or frac < 0.0 or frac > 1.0:
            raise InputErrorRef(f"malformed Bracken output (fraction out of range): {path}:{lineno}")
        rows.append((lineno, taxid, frac_text))
    return rows


def units_of(text: str, where: str) -> int:
    try:
        value = Decimal(text) * SCALE
    except InvalidOperation:
        raise InputErrorRef(f"malformed Bracken output (fraction): {where}") from None
    if value != value.to_integral_value():
        raise InputErrorRef(f"Bracken fraction x 100000 not an integer ({text}): {where}")
    return int(value)


def ntm_units(braken: str, family: set[str], mtbc: set[str]) -> tuple[int, int]:
    rows = [r for r in bracken_rows(braken) if r[1] in family and r[1] not in mtbc]
    return len(rows), sum(units_of(frac, f"{braken}:{lineno}") for lineno, _, frac in rows)


def main(argv: list[str]) -> int:
    if len(argv) not in (4, 5):
        print(__doc__, file=sys.stderr)
        return 2
    threshold = Decimal(argv[4]) if len(argv) == 5 else Decimal("0.02")
    try:
        n, units = ntm_units(argv[1], taxids(argv[2]), taxids(argv[3]))
    except InputErrorRef as exc:
        print(f"input error: {exc}", file=sys.stderr)
        return 3
    exact = f"{units // SCALE}.{units % SCALE:05d}"
    print(f"ntm_rows\t{n}\nntm_fraction\t{exact}0\nntm_fraction_exact\t{exact}\nntm_fraction_units\t{units}\n"
          f"at_or_above\t{'yes' if units >= threshold * SCALE else 'no'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
