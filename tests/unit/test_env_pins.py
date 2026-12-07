"""Pinned tool environments (§96 A: SpoTyping): lock table of conda-meta and its SHA-256 check."""

from __future__ import annotations

import dataclasses
import hashlib
import json
import sys
from pathlib import Path

import pytest

from gma_core.cli import _check_spotyping as check_spotyping
from gma_core.config import ENGINE_PARAMETERS, SCHEDULING_PARAMETERS
from gma_core.errors import ResourceError
from gma_core.resources import (
    EnvPin,
    default_prefix,
    env_lock_text,
    environment_prefix,
    load_pins,
    verify_environment,
)


def _prefix(tmp_path: Path) -> Path:
    meta = tmp_path / "env" / "conda-meta"
    meta.mkdir(parents=True)
    for name, ver in (("spotyping", "2.1"), ("python", "2.7.18")):
        (meta / f"{name}-{ver}.json").write_text(
            json.dumps(
                {
                    "name": name,
                    "version": ver,
                    "build": "b0",
                    "subdir": "noarch",
                    "sha256": "ab" * 32,
                    "fn": f"{name}-{ver}.tar.bz2",
                    "channel": "file:///store/conda/noarch",
                }
            )
        )
    return tmp_path / "env"


def test_lock_text_and_check(tmp_path: Path) -> None:
    prefix = _prefix(tmp_path)
    text = env_lock_text(prefix)
    assert text.splitlines()[0].split("\t") == [
        "name",
        "version",
        "build",
        "channel",
        "subdir",
        "sha256",
        "file",
    ]
    assert [ln.split("\t")[0] for ln in text.splitlines()[1:]] == ["python", "spotyping"]
    assert text.splitlines()[1].split("\t")[3] == "conda"  # channel name without the subdir
    pins = dataclasses.replace(
        load_pins(),
        environments={
            "spotyping": EnvPin(
                "spotyping",
                str(prefix),
                "env/x.lock.tsv",
                hashlib.sha256(text.encode()).hexdigest(),
                "2.1",
                "test",
            )
        },
    )
    assert verify_environment("spotyping", pins) == prefix
    (prefix / "conda-meta" / "extra-1.0.json").write_text(
        json.dumps(
            {
                "name": "extra",
                "version": "1.0",
                "build": "b0",
                "subdir": "noarch",
                "sha256": "cd" * 32,
                "fn": "x",
            }
        )
    )
    with pytest.raises(ResourceError, match="lock table SHA-256"):
        verify_environment("spotyping", pins)


def _pins_for(prefix: Path, default: str = "/nonexistent/lab/gma_spo_v2"):
    lock = hashlib.sha256(env_lock_text(prefix).encode()).hexdigest()
    env = EnvPin("spotyping", default, "env/x.lock.tsv", lock, "2.1", "t")
    return dataclasses.replace(load_pins(), environments={"spotyping": env})


VAR = "GMA_V2_SPOTYPING_PREFIX"


def test_spotyping_location_setting_then_variable_then_default(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # PI decision B (12-03): the laboratory default stays; another installation gives the location by the
    # setting run.spotyping_prefix or the environment variable GMA_V2_SPOTYPING_PREFIX (setting first)
    prefix = _prefix(tmp_path)
    pins = _pins_for(prefix)
    monkeypatch.delenv(VAR, raising=False)
    assert environment_prefix("spotyping", pins) == (
        Path("/nonexistent/lab/gma_spo_v2"),
        "engine default (next to the main environment)",
    )
    monkeypatch.setenv(VAR, str(prefix))
    assert environment_prefix("spotyping", pins) == (prefix, f"environment variable {VAR}")
    assert environment_prefix("spotyping", pins, "/other/env") == (
        Path("/other/env"),
        "setting run.spotyping_prefix",
    )
    monkeypatch.setenv("HOME", str(tmp_path))
    assert environment_prefix("spotyping", pins, "~/env")[0] == prefix  # '~' expanded
    monkeypatch.chdir(tmp_path)
    assert environment_prefix("spotyping", pins, "env")[0] == prefix  # relative to the current directory
    where, _ = environment_prefix("spotyping", pins)
    assert verify_environment("spotyping", pins, where) == prefix
    c = check_spotyping(pins, "")
    assert c.ok and c.detail.endswith(f"({prefix}; from environment variable {VAR})")


def test_spotyping_location_missing_tells_how_to_give_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pins = _pins_for(_prefix(tmp_path))
    monkeypatch.delenv(VAR, raising=False)
    with pytest.raises(ResourceError, match="setting run.spotyping_prefix or the environment variable "
                                            "GMA_V2_SPOTYPING_PREFIX"):
        verify_environment("spotyping", pins)  # the pinned default does not exist here
    c = check_spotyping(pins, str(tmp_path / "elsewhere"))
    assert not c.ok and c.name == "environment:spotyping" and "has no conda-meta" in c.detail


def test_spotyping_location_setting_is_defined_and_changes_no_result() -> None:
    d = {p.name: p for p in ENGINE_PARAMETERS}["run.spotyping_prefix"]
    assert (d.type, d.default, d.user_overridable) == ("str", "", True)
    assert "run.spotyping_prefix" in SCHEDULING_PARAMETERS  # not part of the run identity settings


def test_spotyping_default_is_next_to_the_main_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    # no laboratory path in the engine pins (public tree); in the laboratory the folder next to the main
    # environment is the same installation as before (envs/gma_spo_v2 beside envs/gma_v2_dev)
    pin = load_pins().environments["spotyping"]
    assert pin.prefix == "gma_spo_v2" and not Path(pin.prefix).is_absolute()
    assert default_prefix(pin) == Path(sys.prefix).parent / "gma_spo_v2"
    monkeypatch.delenv(VAR, raising=False)
    assert environment_prefix("spotyping")[0] == Path(sys.prefix).parent / "gma_spo_v2"


def test_spotyping_pin_matches_the_repository_lock_table() -> None:
    pin = load_pins().environments["spotyping"]
    lock = Path(__file__).resolve().parents[2] / pin.lock_file
    assert hashlib.sha256(lock.read_bytes()).hexdigest() == pin.lock_sha256
    assert pin.version == "2.1" and "\tspotyping\t" not in lock.read_text()  # name is the first column
    assert any(ln.startswith("spotyping\t2.1\thdfd78af_4\t") for ln in lock.read_text().splitlines())
