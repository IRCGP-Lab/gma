"""Resource bundles (gma_rdb, gma_ldb) and engine pins.

The engine pins (pins.toml in this package) fix, for each bundle, the SHA-256
of its MANIFEST.sha256 file. A bundle is accepted only when:
  * the MANIFEST file hash equals the pin,
  * every listed file exists and matches its listed SHA-256,
  * no unlisted file is present, and
  * VERSION equals the pinned version.
Any difference raises ResourceError (DECISIONS §75, §78 draft).

The pins also fix the MTBC taxid list of each Kraken2 database (DECISIONS §79;
<resources root>/taxonomy/<database>/mtbc_taxids.tsv, built from the database
file taxo.k2d by scripts/build_mtbc_taxids.py): a list is accepted only when
its SHA-256 and entry count equal the pin.

The pins also fix the Kraken2/Bracken database copies of v2 (DECISIONS §82;
<resources root>/kraken2/<database>/): the folder must hold exactly the pinned files
with the pinned sizes and SHA-256 (files above the hash limit are size-checked unless a
full check is asked for; the copies are read-only).

The pins also fix the assay pack (2.2.1, [assay_pack]; <resources root>/<directory>/): the Hyb and Amp
design files, the spike-in reference with its BWA index and BEDs, and the v1 Amp QC BED, given on request
outside the public release. It is checked as a bundle, only for the assays it serves (Hyb, Amp); a missing
pack raises AssayPackError (exit 10, ASSAY_PACK_MISSING), a pack that differs from the pin ResourceError.
Design pins with package = "assay_pack" are files of the pack folder.

The resources root is given with --resources or the GMA_V2_RESOURCES
environment variable; there is no silent default.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import threading
import tomllib
from dataclasses import dataclass, field
from importlib import resources as importlib_resources
from pathlib import Path, PurePosixPath

from ..errors import ASSAY_PACK_MISSING, AssayPackError, ResourceError
from .taxonomy import TaxidList, parse_taxid_list

RESOURCES_ENV = "GMA_V2_RESOURCES"
# Where a pinned tool environment is looked for (PI decision B, 2026-12-03): the setting run.<name>_prefix,
# else this environment variable, else the prefix of the pin (the laboratory installation). The environment
# is accepted at any location only when its conda-meta lock table has the pinned SHA-256.
ENV_PREFIX_VARIABLES = {"spotyping": "GMA_V2_SPOTYPING_PREFIX"}
_MANIFEST_LINE = re.compile(r"([0-9a-f]{64}) [ *](.+)")


@dataclass(frozen=True)
class BundlePin:
    name: str
    version: str
    directory: str
    manifest_file: str
    manifest_sha256: str
    manifest_entries: int
    source_repository: str
    source_commit: str
    source_path: str


@dataclass(frozen=True)
class Bundle:
    pin: BundlePin
    path: Path

    def file(self, relative: str) -> Path:
        return self.path / relative

    def record(self) -> dict[str, str]:
        return {
            "version": self.pin.version,
            "directory": self.pin.directory,
            "manifest_sha256": self.pin.manifest_sha256,
            "source_commit": self.pin.source_commit,
        }


@dataclass(frozen=True)
class TaxonomyPin:
    """Pinned MTBC taxid list of one Kraken2 database (DECISIONS §79)."""

    database: str
    file: str
    sha256: str
    entries: int
    root_taxid: int
    assays: list[str]
    runtime_db_path: str
    taxo_k2d_sha256: str
    opts_k2d_sha256: str
    hash_k2d_sha256: str
    identity_record: str
    builder: str


@dataclass(frozen=True)
class KrakenFilePin:
    name: str
    sha256: str
    size: int


@dataclass(frozen=True)
class KrakenDbPin:
    """Pinned Kraken2/Bracken database copy (DECISIONS §82)."""

    database: str
    directory: str
    files: tuple[KrakenFilePin, ...]


@dataclass(frozen=True)
class KrakenDb:
    pin: KrakenDbPin
    path: Path
    hashed: tuple[str, ...]
    size_only: tuple[str, ...]

    def record(self) -> dict[str, str]:
        return {"directory": self.pin.directory,
                "files": str(len(self.pin.files)),
                "hashed": ",".join(self.hashed) or "-",
                "size_checked_only": ",".join(self.size_only) or "-"}


@dataclass(frozen=True)
class DesignPin:
    """Pinned assay design file shipped in a wrapper package (DECISIONS §83)."""

    name: str
    package: str
    file: str
    sha256: str
    lines: int
    source: str


@dataclass(frozen=True)
class ReferencePin:
    """Pinned reference FASTA (v1 REFER) and its index (F13 depth, DECISIONS §79)."""

    name: str
    file: str
    sha256: str
    fai_file: str
    fai_sha256: str
    length: int
    source: str


@dataclass(frozen=True)
class Reference:
    pin: ReferencePin
    fasta: Path
    fai: Path


@dataclass(frozen=True)
class SpeciesDbPin:
    """Pinned gma_sdb release (SPEC_gma_sdb_format_v1; DECISIONS §87-§89): the SHA-256 of its MANIFEST.tsv.
    The folder <resources root>/<directory>/ holds the git and the external files at their MANIFEST paths."""
    name: str
    version: str
    directory: str
    manifest_sha256: str
    source_repository: str
    source_commit: str
    source_path: str
    external_path: str


@dataclass(frozen=True)
class UpstreamFilePin:
    """A data file of the upstream stages: <resources root>/<file> with this SHA-256."""

    name: str
    file: str
    sha256: str
    source: str


@dataclass(frozen=True)
class AssayPackPin:
    """The assay pack (2.2.1): a bundle checked like gma_rdb, required only by the listed assays."""

    version: str
    directory: str
    manifest_file: str
    manifest_sha256: str
    manifest_entries: int
    assays: tuple[str, ...]
    source: str

    def bundle_pin(self) -> BundlePin:
        return BundlePin(name="assay_pack", version=self.version, directory=self.directory,
                         manifest_file=self.manifest_file, manifest_sha256=self.manifest_sha256,
                         manifest_entries=self.manifest_entries, source_repository="-", source_commit="-",
                         source_path="-")


@dataclass(frozen=True)
class EnvPin:
    """A fixed conda environment of a tool outside the main environment (§96 A: SpoTyping): its prefix and the
    SHA-256 of its lock table (env_lock_text of the prefix's conda-meta; the table is env/<lock_file>)."""

    name: str
    prefix: str
    lock_file: str
    lock_sha256: str
    version: str
    source: str


@dataclass(frozen=True)
class Pins:
    bundles: dict[str, BundlePin]
    tools: dict[str, str]
    sha256: str
    taxonomy: dict[str, TaxonomyPin] = field(default_factory=dict)
    references: dict[str, ReferencePin] = field(default_factory=dict)
    kraken2_db: dict[str, KrakenDbPin] = field(default_factory=dict)
    design: dict[str, DesignPin] = field(default_factory=dict)
    species_db: dict[str, SpeciesDbPin] = field(default_factory=dict)
    upstream: dict[str, UpstreamFilePin] = field(default_factory=dict)
    environments: dict[str, EnvPin] = field(default_factory=dict)
    assay_pack: AssayPackPin | None = None


ENV_LOCK_HEADER = "name\tversion\tbuild\tchannel\tsubdir\tsha256\tfile\n"


def env_lock_text(prefix: Path) -> str:
    """Lock table of a conda environment from its conda-meta records (as scripts/build_env_lock.py)."""
    rows = []
    for f in sorted((prefix / "conda-meta").glob("*.json")):
        d = json.loads(f.read_text(encoding="utf-8"))
        subdir = d.get("subdir") or "-"
        parts = [x for x in (d.get("channel") or "").rstrip("/").split("/") if x]
        if parts and parts[-1] == subdir:
            parts = parts[:-1]
        rows.append([d["name"], d["version"], d["build"], parts[-1] if parts else "-", subdir,
                     d.get("sha256") or "-", d.get("fn") or "-"])
    rows.sort()
    return ENV_LOCK_HEADER + "".join("\t".join(r) + "\n" for r in rows)


def default_prefix(pin: EnvPin) -> Path:
    """The default location of a pinned environment: the prefix of the pin; a relative prefix is a folder next
    to the main environment (the parent folder of sys.prefix), as the laboratory installation has it."""
    p = Path(pin.prefix)
    return p if p.is_absolute() else Path(sys.prefix).parent / p


def environment_prefix(name: str, pins: Pins | None = None, configured: str = "") -> tuple[Path, str]:
    """Where the pinned environment `name` is looked for, and where that location came from: the setting
    run.<name>_prefix (`configured`), else the environment variable ENV_PREFIX_VARIABLES[name], else
    default_prefix. For the first two '~' is expanded and a relative location is taken from the current
    directory."""
    pins = pins or load_pins()
    pin = pins.environments.get(name)
    if pin is None:
        raise ResourceError(f"no pinned environment {name!r}")
    variable = ENV_PREFIX_VARIABLES.get(name)
    if configured:
        return Path(configured).expanduser().absolute(), f"setting run.{name}_prefix"
    if variable and os.environ.get(variable):
        return Path(os.environ[variable]).expanduser().absolute(), f"environment variable {variable}"
    return default_prefix(pin), "engine default (next to the main environment)"


def verify_environment(name: str, pins: Pins | None = None,
                       prefix: str | os.PathLike[str] | None = None) -> Path:
    """The prefix of a pinned environment whose conda-meta lock table has the pinned SHA-256: `prefix` (from
    environment_prefix) or else default_prefix."""
    pins = pins or load_pins()
    pin = pins.environments.get(name)
    if pin is None:
        raise ResourceError(f"no pinned environment {name!r}")
    prefix = Path(prefix) if prefix else default_prefix(pin)
    variable = ENV_PREFIX_VARIABLES.get(name)
    hint = (f"; give the location of the {name} environment with the setting run.{name}_prefix or the "
            f"environment variable {variable}") if variable else ""
    if not (prefix / "conda-meta").is_dir():
        raise ResourceError(f"environment {name}: {prefix} has no conda-meta{hint}")
    got = hashlib.sha256(env_lock_text(prefix).encode("utf-8")).hexdigest()
    if got != pin.lock_sha256:
        raise ResourceError(f"environment {name}: lock table SHA-256 {got[:12]} differs from the pin "
                            f"{pin.lock_sha256[:12]} ({prefix})")
    return prefix


# Files larger than this are size-checked at run time (hash.k2d of the standard database is
# about 100 GB); `preflight --full-hash` hashes them too.
VERIFY_HASH_LIMIT_BYTES = 1 << 30


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_pins() -> Pins:
    raw = importlib_resources.files(__package__).joinpath("pins.toml").read_bytes()
    try:
        data = tomllib.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise ResourceError(f"engine pins.toml is invalid: {exc}") from exc
    if data.get("schema") != "gma.pins.v1":
        raise ResourceError("engine pins.toml: unexpected schema")
    bundles: dict[str, BundlePin] = {}
    for name, entry in sorted(data.get("bundles", {}).items()):
        try:
            bundles[name] = BundlePin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: bundle {name}: {exc}") from exc
    tools = {str(k): str(v) for k, v in sorted(data.get("tools", {}).items())}
    taxonomy: dict[str, TaxonomyPin] = {}
    for name, entry in sorted(data.get("taxonomy", {}).items()):
        try:
            taxonomy[name] = TaxonomyPin(database=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: taxonomy {name}: {exc}") from exc
    references: dict[str, ReferencePin] = {}
    for name, entry in sorted(data.get("references", {}).items()):
        try:
            references[name] = ReferencePin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: reference {name}: {exc}") from exc
    kraken2_db: dict[str, KrakenDbPin] = {}
    for name, entry in sorted(data.get("kraken2_db", {}).items()):
        try:
            files = tuple(KrakenFilePin(**f) for f in entry["files"])
            kraken2_db[name] = KrakenDbPin(database=name, directory=entry["directory"], files=files)
        except (TypeError, KeyError) as exc:
            raise ResourceError(f"engine pins.toml: kraken2_db {name}: {exc}") from exc
        if len({f.name for f in files}) != len(files):
            raise ResourceError(f"engine pins.toml: kraken2_db {name}: duplicate file")
    design: dict[str, DesignPin] = {}
    for name, entry in sorted(data.get("design", {}).items()):
        try:
            design[name] = DesignPin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: design {name}: {exc}") from exc
    species_db: dict[str, SpeciesDbPin] = {}
    for name, entry in sorted(data.get("species_db", {}).items()):
        try:
            species_db[name] = SpeciesDbPin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: species_db {name}: {exc}") from exc
    upstream: dict[str, UpstreamFilePin] = {}
    for name, entry in sorted(data.get("upstream", {}).items()):
        try:
            upstream[name] = UpstreamFilePin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: upstream {name}: {exc}") from exc
    environments: dict[str, EnvPin] = {}
    for name, entry in sorted(data.get("environments", {}).items()):
        try:
            environments[name] = EnvPin(name=name, **entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: environments {name}: {exc}") from exc
    assay_pack = None
    if "assay_pack" in data:
        try:
            entry = dict(data["assay_pack"])
            entry["assays"] = tuple(entry.get("assays", ()))
            assay_pack = AssayPackPin(**entry)
        except TypeError as exc:
            raise ResourceError(f"engine pins.toml: assay_pack: {exc}") from exc
    if not bundles:
        raise ResourceError("engine pins.toml lists no bundles")
    return Pins(bundles=bundles, tools=tools, sha256=hashlib.sha256(raw).hexdigest(),
                taxonomy=taxonomy, references=references, kraken2_db=kraken2_db, design=design,
                species_db=species_db, upstream=upstream, environments=environments, assay_pack=assay_pack)


def verify_upstream_files(root: Path, names: list[str] | None = None,
                          pins: Pins | None = None) -> dict[str, Path]:
    """Paths of the pinned upstream files (all, or the given names), each checked against its SHA-256."""
    pins = pins or load_pins()
    out = {}
    for name in names if names is not None else sorted(pins.upstream):
        pin = pins.upstream.get(name)
        if pin is None:
            raise ResourceError(f"upstream resource {name} is not pinned")
        path = Path(root) / pin.file
        if not path.is_file():
            raise ResourceError(f"upstream resource {name}: {path} not found")
        actual = sha256_file(path)
        if actual != pin.sha256:
            raise ResourceError(
                f"upstream resource {name}: {path} SHA-256 {actual} differs from the pin {pin.sha256}")
        out[name] = path
    return out


def resources_root(cli_value: str | os.PathLike[str] | None) -> Path:
    value = cli_value if cli_value else os.environ.get(RESOURCES_ENV)
    if not value:
        raise ResourceError(
            f"resource directory not set: use --resources DIR or set {RESOURCES_ENV}"
        )
    root = Path(value)
    if not root.is_dir():
        raise ResourceError(f"resource directory does not exist: {root}")
    return root.absolute()


def read_manifest(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc
    for lineno, line in enumerate(text.splitlines(), start=1):
        match = _MANIFEST_LINE.fullmatch(line)
        if not match:
            raise ResourceError(f"{path}:{lineno}: malformed MANIFEST line")
        digest, rel = match.groups()
        pure = PurePosixPath(rel)
        if pure.is_absolute() or ".." in pure.parts:
            raise ResourceError(f"{path}:{lineno}: unsafe path {rel}")
        if rel in entries:
            raise ResourceError(f"{path}:{lineno}: duplicate entry {rel}")
        entries[rel] = digest
    return entries


def verify_bundle(root: Path, pin: BundlePin) -> Bundle:
    """Verify one bundle completely against its pin. Raises ResourceError."""
    bundle_dir = root / pin.directory
    label = f"{pin.name} {pin.version} ({bundle_dir})"
    if not bundle_dir.is_dir():
        raise ResourceError(f"{label}: bundle directory not found")
    manifest_path = bundle_dir / pin.manifest_file
    if not manifest_path.is_file():
        raise ResourceError(f"{label}: {pin.manifest_file} not found")
    actual = sha256_file(manifest_path)
    if actual != pin.manifest_sha256:
        raise ResourceError(
            f"{label}: {pin.manifest_file} SHA-256 {actual} differs from the engine pin "
            f"{pin.manifest_sha256}"
        )
    entries = read_manifest(manifest_path)
    if len(entries) != pin.manifest_entries:
        raise ResourceError(
            f"{label}: MANIFEST lists {len(entries)} files, pin says {pin.manifest_entries}"
        )
    mismatched: list[str] = []
    for rel, digest in sorted(entries.items()):
        file_path = bundle_dir / rel
        if not file_path.is_file():
            mismatched.append(f"{rel} (missing)")
        elif sha256_file(file_path) != digest:
            mismatched.append(f"{rel} (SHA-256 differs)")
    present = {
        p.relative_to(bundle_dir).as_posix()
        for p in bundle_dir.rglob("*")
        if p.is_file() or p.is_symlink()
    }
    extra = sorted(present - set(entries) - {pin.manifest_file})
    mismatched.extend(f"{rel} (not in MANIFEST)" for rel in extra)
    if mismatched:
        shown = "; ".join(mismatched[:10])
        more = f"; and {len(mismatched) - 10} more" if len(mismatched) > 10 else ""
        raise ResourceError(f"{label}: MANIFEST check failed: {shown}{more}")
    version_file = bundle_dir / "VERSION"
    if "VERSION" in entries:
        found = version_file.read_text(encoding="utf-8").strip()
        if found != pin.version:
            raise ResourceError(f"{label}: VERSION is {found}, pin says {pin.version}")
    return Bundle(pin=pin, path=bundle_dir)


def verify_all(root: Path, pins: Pins | None = None) -> dict[str, Bundle]:
    pins = pins or load_pins()
    return {name: verify_bundle(root, pin) for name, pin in sorted(pins.bundles.items())}


# The assay pack checked in this process (verify_assay_pack): design files of the pack are read from it.
_ASSAY_PACK: dict[str, Bundle] = {}
_ASSAY_PACK_LOCK = threading.Lock()


def assay_pack_required(assay: str, pins: Pins | None = None) -> bool:
    pins = pins or load_pins()
    return pins.assay_pack is not None and assay in pins.assay_pack.assays


def verify_assay_pack(root: Path, pins: Pins | None = None) -> Bundle:
    """Check the assay pack in the resources root against its pin and keep it for design_file.
    No pack folder or no MANIFEST: AssayPackError (exit 10). A pack that differs: ResourceError (exit 4)."""
    pins = pins or load_pins()
    pin = pins.assay_pack
    if pin is None:
        raise ResourceError("engine pins.toml: no assay_pack")
    where = root / pin.directory / pin.manifest_file
    if not where.is_file():
        raise AssayPackError(f"{ASSAY_PACK_MISSING}\nExpected assay pack {pin.version} at {where.parent}/ "
                             f"(extract the pack file into the resources root {root}/).")
    bundle = verify_bundle(root, pin.bundle_pin())
    with _ASSAY_PACK_LOCK:
        _ASSAY_PACK["pack"] = bundle
    return bundle


def verified_assay_pack() -> Bundle | None:
    """The assay pack checked in this process, if any."""
    with _ASSAY_PACK_LOCK:
        return _ASSAY_PACK.get("pack")


def forget_assay_pack() -> None:
    """Forget the checked assay pack (tests)."""
    with _ASSAY_PACK_LOCK:
        _ASSAY_PACK.clear()


def _assay_pack_dir(pins: Pins) -> Path:
    pack = verified_assay_pack()
    if pack is None:  # not checked by the command (e.g. a script): the resources root of the environment
        value = os.environ.get(RESOURCES_ENV)
        if not value or not Path(value).is_dir():
            raise AssayPackError(f"{ASSAY_PACK_MISSING}\n"
                                 f"No resources root to look in ({RESOURCES_ENV} not set)")
        pack = verify_assay_pack(Path(value).absolute(), pins)
    return pack.path


def verify_taxid_list(root: Path, pin: TaxonomyPin) -> TaxidList:
    """Verify the MTBC taxid list of one database against its pin. Raises ResourceError."""
    path = root / pin.file
    label = f"MTBC taxid list {pin.database} ({path})"
    if not path.is_file():
        raise ResourceError(f"{label}: not found")
    actual = sha256_file(path)
    if actual != pin.sha256:
        raise ResourceError(f"{label}: SHA-256 {actual} differs from the engine pin {pin.sha256}")
    taxids, names = parse_taxid_list(path, pin.root_taxid)
    if len(taxids) != pin.entries:
        raise ResourceError(f"{label}: {len(taxids)} taxids, pin says {pin.entries}")
    return TaxidList(database=pin.database, path=path, sha256=actual, taxids=taxids, names=names)


def taxid_list_for(root: Path, database: str, root_taxid: int, pins: Pins | None = None) -> TaxidList:
    """The verified taxid list of a database (the engine parameter species.kraken2_db)."""
    pins = pins or load_pins()
    pin = pins.taxonomy.get(database)
    if pin is None:
        raise ResourceError(f"no pinned MTBC taxid list for Kraken2 database {database!r}")
    if pin.root_taxid != root_taxid:
        raise ResourceError(f"MTBC taxid list {database}: root taxid {pin.root_taxid}, "
                            f"configuration says {root_taxid}")
    return verify_taxid_list(root, pin)


def verify_all_taxid_lists(root: Path, pins: Pins | None = None) -> dict[str, TaxidList]:
    pins = pins or load_pins()
    return {name: verify_taxid_list(root, pin) for name, pin in sorted(pins.taxonomy.items())}


def verify_reference(root: Path, pin: ReferencePin) -> Reference:
    """Verify the pinned reference FASTA and its .fai. Raises ResourceError."""
    out = []
    for rel, digest in ((pin.file, pin.sha256), (pin.fai_file, pin.fai_sha256)):
        path = root / rel
        if not path.is_file():
            raise ResourceError(f"reference {pin.name}: {path} not found")
        actual = sha256_file(path)
        if actual != digest:
            raise ResourceError(f"reference {pin.name}: {path} SHA-256 {actual} differs from the "
                                f"engine pin {digest}")
        out.append(path)
    return Reference(pin=pin, fasta=out[0], fai=out[1])


def verify_all_references(root: Path, pins: Pins | None = None) -> dict[str, Reference]:
    pins = pins or load_pins()
    return {name: verify_reference(root, pin) for name, pin in sorted(pins.references.items())}


def bundle_dir(root: Path, name: str, pins: Pins | None = None) -> Path:
    """Folder of a pinned bundle under the resource root (not verified; see verify_bundle)."""
    pins = pins or load_pins()
    return Path(root) / pins.bundles[name].directory


def verify_kraken2_db(root: Path, pin: KrakenDbPin,
                      hash_limit_bytes: int | None = VERIFY_HASH_LIMIT_BYTES) -> KrakenDb:
    """Verify one Kraken2 database copy (DECISIONS §82). hash_limit_bytes=None hashes every
    file. Raises ResourceError."""
    folder = Path(root) / pin.directory
    label = f"Kraken2 database {pin.database} ({folder})"
    if not folder.is_dir():
        raise ResourceError(f"{label}: folder not found")
    present = sorted(p.name for p in folder.iterdir())
    expected = sorted(f.name for f in pin.files)
    if present != expected:
        extra = sorted(set(present) - set(expected))
        missing = sorted(set(expected) - set(present))
        raise ResourceError(f"{label}: files differ from the pin (missing: {missing or '-'}; "
                            f"not pinned: {extra or '-'})")
    hashed, size_only = [], []
    for f in pin.files:
        path = folder / f.name
        size = path.stat().st_size
        if size != f.size:
            raise ResourceError(f"{label}: {f.name} has {size} bytes, pin says {f.size}")
        if hash_limit_bytes is not None and size > hash_limit_bytes:
            size_only.append(f.name)
            continue
        actual = sha256_file(path)
        if actual != f.sha256:
            raise ResourceError(f"{label}: {f.name} SHA-256 {actual} differs from the pin {f.sha256}")
        hashed.append(f.name)
    return KrakenDb(pin=pin, path=folder, hashed=tuple(hashed), size_only=tuple(size_only))


def kraken2_db_for(root: Path, database: str, pins: Pins | None = None,
                   hash_limit_bytes: int | None = VERIFY_HASH_LIMIT_BYTES) -> KrakenDb:
    """The verified database copy named by the parameter species.kraken2_db."""
    pins = pins or load_pins()
    pin = pins.kraken2_db.get(database)
    if pin is None:
        raise ResourceError(f"no pinned Kraken2 database copy {database!r}")
    return verify_kraken2_db(root, pin, hash_limit_bytes)


def design_file(name: str, pins: Pins | None = None) -> Path:
    """Path of a pinned design file, verified (SHA-256, line count): a file of a package, or of the assay
    pack (package = "assay_pack"; the pack checked by the command, else the one in GMA_V2_RESOURCES)."""
    pins = pins or load_pins()
    pin = pins.design.get(name)
    if pin is None:
        raise ResourceError(f"no pinned design file {name!r}")
    if pin.package == "assay_pack":
        path = _assay_pack_dir(pins) / pin.file
    else:
        try:
            path = Path(str(importlib_resources.files(pin.package).joinpath(pin.file)))
        except ModuleNotFoundError as exc:
            raise ResourceError(f"design file {name}: package {pin.package} not installed") from exc
    if not path.is_file():
        raise ResourceError(f"design file {name}: {path} not found")
    data = path.read_bytes()
    actual = hashlib.sha256(data).hexdigest()
    if actual != pin.sha256:
        raise ResourceError(f"design file {name}: {path} SHA-256 {actual} differs from the pin {pin.sha256}")
    if data.count(b"\n") != pin.lines:
        raise ResourceError(f"design file {name}: {data.count(b'\n')} lines, pin says {pin.lines}")
    return path
