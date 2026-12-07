"""2.2.1 (b): texts a user sees carry no internal references: command help, config show, and every string
constant of the engine packages that is not a docstring or a parameter description (error messages, stage
reasons, log lines, VCF and BAM header texts); string values of pins.toml and the assay profiles carry no
internal repository names or server paths. Parameter descriptions are not printed (config show prints
parameter, value, default, source, user_overridable and unit) and keep their design references."""

from __future__ import annotations

import ast
import re
import subprocess
import tomllib
from pathlib import Path

import pytest
from conftest import pin_threads, require_command

CODEX = "GMA" + "_Codex"  # built from parts: the public tree check looks for the word
INTERNAL = re.compile(r"§|DECISIONS|design v3|" + CODEX + r"|\b[Tt]erminal [123]\b|\bTASK\b|HANDOFF|"
                      r"(?<![A-Za-z0-9_.-])/(?:data|storage|home)/")
# words only: the outputs of config show name this installation's own folders (resources, environments)
WORDS = re.compile(r"§|DECISIONS|design v3|" + CODEX + r"|\b[Tt]erminal [123]\b|\bTASK\b|HANDOFF")
COMMANDS = ("gmawgs", "gmahyb", "gmaamp")


def _internal(text: str) -> list[str]:
    return sorted({m.group(0) for m in INTERNAL.finditer(text)})


def _engine_sources(repo_root: Path) -> list[Path]:
    return sorted(p for p in (repo_root / "packages").glob("*/src/**/*.py"))


def _skipped_constants(tree: ast.AST) -> set[int]:
    """ids of docstring constants and of the constants inside ParamDef descriptions (7th argument)."""
    out: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant):
                out.add(id(body[0].value))
        if isinstance(node, ast.Call) and getattr(node.func, "id", None) == "ParamDef":
            parts = [*node.args[6:7], *(k.value for k in node.keywords if k.arg == "description")]
            out.update(id(n) for part in parts for n in ast.walk(part))
    return out


def test_engine_string_constants_have_no_internal_references(repo_root: Path) -> None:
    found = []
    for path in _engine_sources(repo_root):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        skipped = _skipped_constants(tree)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in skipped:
                if hits := _internal(node.value):
                    found.append(f"{path.relative_to(repo_root)}:{node.lineno}: {hits}")
    assert found == []


def test_pins_and_profiles_name_no_internal_places(repo_root: Path) -> None:
    files = [repo_root / "packages/gma_core/src/gma_core/resources/pins.toml",
             *sorted((repo_root / "packages").glob("*/src/*/profile.toml"))]
    place = re.compile(CODEX + r"|v1-baseline|runtime/|manifests/|"
                       r"(?<![A-Za-z0-9_.-])/(?:data|storage|home)/")

    def strings(value):
        if isinstance(value, str):
            yield value
        elif isinstance(value, dict):
            for v in value.values():
                yield from strings(v)
        elif isinstance(value, list):
            for v in value:
                yield from strings(v)

    for path in files:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
        bad = [s for s in strings(data) if place.search(s)]
        assert bad == [], path.name


def test_the_scan_finds_what_it_should() -> None:
    assert _internal("refused (§85)") == ["§"]
    data, storage = "/" + "data/", "/" + "storage/"
    assert _internal(f"see {data}x and {storage}y") == [data, storage]
    assert _internal("snpeff/data/H37Rv_who/genes.gff.gz") == []
    assert _internal("the C-terminal end; T1 answer") == []
    tree = ast.parse('ParamDef("a", "int", 0, "unit", "engine", True, "desc §1")\nx = "msg §2"\n')
    skipped = _skipped_constants(tree)
    kept = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and id(n) not in skipped]
    assert "msg §2" in kept and "desc §1" not in kept


def _help(exe: str, args: list[str]) -> str:
    cp = subprocess.run([exe, *args], capture_output=True, text=True, check=False)
    assert cp.returncode == 0, (args, cp.stderr)
    return cp.stdout


@pytest.mark.parametrize("command", COMMANDS)
def test_command_help_has_no_internal_references(command: str) -> None:
    exe = require_command(command)
    top = _help(exe, ["--help"])
    subcommands = re.findall(r"^    ([a-z][a-z-]+)(?:\s{2,}|$)", top, re.M)  # the COMMAND list
    assert {"run", "interpret", "config", "version"} <= set(subcommands), top
    texts = {"--help": top}
    for name in subcommands:
        texts[f"{name} --help"] = _help(exe, [name, "--help"])
    texts["config show --help"] = _help(exe, ["config", "show", "--help"])
    assert {k: _internal(v) for k, v in texts.items() if _internal(v)} == {}


@pytest.mark.resources
@pytest.mark.parametrize("command", COMMANDS)
def test_config_show_has_no_internal_references(command: str, resources_dir: Path) -> None:
    import os

    exe = require_command(command)
    env = {**os.environ, "GMA_V2_RESOURCES": str(resources_dir)}
    for args in (["config", "show"], ["config", "show", "--json"]):
        cp = subprocess.run(pin_threads([exe, *args]), capture_output=True, text=True, env=env, check=False)
        assert cp.returncode == 0, cp.stderr
        assert WORDS.findall(cp.stdout) == [], args
