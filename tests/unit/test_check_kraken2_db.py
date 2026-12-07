"""Kraken2 database folder check (scripts/check_kraken2_db.py; distribution plan v1, C); synthetic."""

from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "check_kraken2_db.py"
FILES = {"hash.k2d": b"hash" * 100, "opts.k2d": b"opts", "taxo.k2d": b"taxo" * 10}


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location("check_kraken2_db", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def db(tmp_path: Path) -> tuple[Path, Path]:
    folder = tmp_path / "K2_SYN"
    folder.mkdir()
    lines = ["[kraken2_db.K2_SYN]", 'directory = "kraken2/K2_SYN"', "files = ["]
    for name, data in FILES.items():
        (folder / name).write_bytes(data)
        digest = hashlib.sha256(data).hexdigest()
        lines.append(f'  {{name = "{name}", sha256 = "{digest}", size = {len(data)}}},')
    pins = tmp_path / "pins.toml"
    pins.write_text("\n".join([*lines, "]"]) + "\n")
    return folder, pins


def _rows(out: str) -> dict[str, str]:
    return {r.split("\t")[0]: r.split("\t")[-1] for r in out.splitlines()[1:]}


def test_ok(tool, db, capsys) -> None:
    folder, pins = db
    assert tool.main([str(folder), "--pins", str(pins)]) == 0
    assert set(_rows(capsys.readouterr().out).values()) == {"ok"}


def test_size_only(tool, db, capsys) -> None:
    folder, pins = db
    (folder / "opts.k2d").write_bytes(b"OPTS")  # same size, other bytes: not seen without hashing
    assert tool.main([str(folder), "--pins", str(pins), "--size-only"]) == 0
    assert set(_rows(capsys.readouterr().out).values()) == {"size ok (not hashed)"}
    assert tool.main([str(folder), "--pins", str(pins)]) == 1
    assert _rows(capsys.readouterr().out)["opts.k2d"] == "sha256 differs"


@pytest.mark.parametrize(
    ("change", "status"),
    [("missing", "missing"), ("extra", "not pinned"), ("size", "size differs"), ("bytes", "sha256 differs")],
)
def test_differences(tool, db, capsys, change: str, status: str) -> None:
    folder, pins = db
    name = "taxo.k2d"
    if change == "missing":
        (folder / name).unlink()
    elif change == "extra":
        name = "extra.txt"
        (folder / name).write_text("x\n")
    elif change == "size":
        (folder / name).write_bytes(b"short")
    else:
        (folder / name).write_bytes(b"TAXO" * 10)
    assert tool.main([str(folder), "--pins", str(pins)]) == 1
    assert _rows(capsys.readouterr().out)[name] == status


def test_unknown_database(tool, db) -> None:
    folder, pins = db
    assert tool.main([str(folder), "--pins", str(pins), "--database", "other"]) == 2


def test_engine_pins_name(tool) -> None:
    """The repository pin lists the 17 files of the standard database checked by the engine."""
    import tomllib

    dbs = tomllib.loads(tool.PINS.read_text(encoding="utf-8"))["kraken2_db"]
    assert len(dbs["K2_DB_standard_251015"]["files"]) == 17
