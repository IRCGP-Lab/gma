"""Output column schemas and validated TSV writing.

Schemas come from gma_core/schemas/output_columns.tsv, generated from output
map r5 by scripts/build_schemas.py (source hashes in schemas/SOURCE.tsv).
Every table the engine writes has exactly the schema columns in schema order;
values may not contain tabs or line breaks.

List columns (output map r6.9, column list_separator; §92 draft output rule 2): the elements of a list
cell are joined by join_list(), which fails when an element contains the list separator ';' (written ';'
or '; '); write_table() fails when a list cell has an empty element.
"""

from __future__ import annotations

import csv
import io
from collections.abc import Mapping, Sequence
from functools import cache
from importlib import resources as importlib_resources
from pathlib import Path

from .errors import SchemaError
from .runner import write_text_atomic

SCHEMA_HEADER = ["file", "assay", "position", "column", "r5_line", "change", "v1_column"]
SUMMARY_FILE = "gDST_summary.tsv"
LIST_SEPARATOR = ";"
# (table, column) -> separator as written; '<DRUG>_Mutation' stands for every drug column (output map r6.9)
LIST_COLUMNS: dict[tuple[str, str], str] = {
    ("gDST_summary.tsv", "Note"): ";",
    ("gDST_summary.tsv", "Large_deletion"): ";",
    ("gDST_summary.tsv", "<DRUG>_Mutation"): ";",
    ("gDST_summary.tsv", "Species_evidence"): "; ",
    ("gDST_summary.tsv", "Species_note"): ";",
    ("drug_calls.tsv", "Mutation"): ";",
    ("drug_calls.tsv", "Note"): "; ",
    ("variants.tsv", "Other_names"): "; ",
    ("variants.tsv", "Drug"): ";",
    ("variants.tsv", "WHO_group"): ";",
    ("variants.tsv", "Evidence_level"): ";",
    ("variants.tsv", "Resistance_level"): ";",
    ("variants.tsv", "Overlap_level"): ";",
    ("variants.tsv", "Note"): "; ",
}


def join_list(items, sep: str = LIST_SEPARATOR, what: str = "list") -> str:
    """Elements (empty ones dropped) joined by sep; '-' when none. Fails when an element contains the list
    separator (§92 draft output rule 2: a note phrase may not contain ';')."""
    vals = [x for x in items if x]
    for v in vals:
        if LIST_SEPARATOR in v:
            raise SchemaError(f"{what}: list element contains the list separator {LIST_SEPARATOR!r}: {v!r}")
    return sep.join(vals) if vals else "-"


def list_separator(file: str, column: str) -> str | None:
    if column.endswith("_Mutation") and file == SUMMARY_FILE:
        column = "<DRUG>_Mutation"
    return LIST_COLUMNS.get((file, column))


def check_list_cells(file: str, columns: Sequence[str], rows: Sequence[Mapping[str, str]]) -> None:
    """A list cell is '-' or elements without empty ones (an element holding the separator would show here
    as a split element)."""
    for col in columns:
        if list_separator(file, col) is None:
            continue
        for i, row in enumerate(rows, start=1):
            v = row.get(col, "-")
            if v != "-" and any(not part.strip() for part in v.split(LIST_SEPARATOR)):
                raise SchemaError(f"{file} row {i}, column {col}: empty list element in {v!r}")


@cache
def _schema_rows() -> tuple[tuple[str, ...], ...]:
    text = importlib_resources.files("gma_core.schemas").joinpath("output_columns.tsv").read_text(
        encoding="utf-8")
    rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
    if not rows or rows[0] != SCHEMA_HEADER:
        raise SchemaError("output_columns.tsv: unexpected header")
    return tuple(tuple(r) for r in rows[1:])


def columns_for(file: str, assay: str) -> list[str]:
    rows = [r for r in _schema_rows() if r[0] == file and r[1] == assay]
    if not rows:
        raise SchemaError(f"no schema for {file} / {assay}")
    rows.sort(key=lambda r: int(r[2]))
    positions = [int(r[2]) for r in rows]
    if positions != list(range(1, len(rows) + 1)):
        raise SchemaError(f"schema positions for {file} / {assay} are not contiguous")
    return [r[3] for r in rows]


def render_table(columns: Sequence[str], rows: Sequence[Mapping[str, str]]) -> str:
    lines = ["\t".join(columns)]
    expected = set(columns)
    for i, row in enumerate(rows, start=1):
        keys = set(row)
        if keys != expected:
            missing = sorted(expected - keys)
            extra = sorted(keys - expected)
            raise SchemaError(f"row {i}: columns differ from schema (missing {missing}, extra {extra})")
        cells = []
        for col in columns:
            value = row[col]
            if not isinstance(value, str):
                raise SchemaError(f"row {i}, column {col}: value is not text: {value!r}")
            if any(ch in value for ch in "\t\r\n"):
                raise SchemaError(f"row {i}, column {col}: value contains a tab or line break")
            if value == "":
                raise SchemaError(f"row {i}, column {col}: empty value")
            cells.append(value)
        lines.append("\t".join(cells))
    return "\n".join(lines) + "\n"


def write_table(path: Path, file: str, assay: str, rows: Sequence[Mapping[str, str]]) -> None:
    columns = columns_for(file, assay)
    check_list_cells(file, columns, rows)
    write_text_atomic(path, render_table(columns, rows))


def check_header(path: Path, file: str, assay: str) -> None:
    """Fail unless the table header equals the schema (column set and order)."""
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    expected = columns_for(file, assay)
    if header != expected:
        raise SchemaError(f"{path}: header differs from the {file} / {assay} schema")
