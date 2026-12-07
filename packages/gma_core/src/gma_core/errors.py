"""Exception hierarchy of the GMA v2 engine.

Every error that should stop a command derives from GmaError and carries the
process exit code that the CLI returns. Errors are never converted into normal
results (DECISIONS §7): callers either handle a specific subclass explicitly or
let it propagate to the CLI.
"""

from __future__ import annotations


class GmaError(Exception):
    """Base class for all engine errors."""

    exit_code = 1


class ConfigError(GmaError):
    """Invalid configuration: unknown key, wrong type, forbidden override."""

    exit_code = 2


class SampleSheetError(GmaError):
    """Invalid or unreadable sample sheet."""

    exit_code = 2


class InputError(GmaError):
    """A required input is missing, unreadable or malformed."""

    exit_code = 3


class ManifestError(InputError):
    """Fail-closed input-manifest validation error (ported from the GMA v2 prototype)."""


class ResourceError(GmaError):
    """A pinned resource bundle is missing or differs from the engine pins."""

    exit_code = 4


class PreflightError(GmaError):
    """One or more preflight checks failed."""

    exit_code = 4


class OutputDirError(GmaError):
    """The output directory violates the output-folder rule (DECISIONS §21)."""

    exit_code = 5


class ToolError(GmaError):
    """An external tool exited with a non-zero status or could not be started."""

    exit_code = 6

    def __init__(self, message: str, argv: list[str] | None = None, returncode: int | None = None):
        super().__init__(message)
        self.argv = list(argv) if argv else []
        self.returncode = returncode


class StageError(GmaError):
    """A stage failed or one or more samples did not complete."""

    exit_code = 7


class EngineStateError(GmaError):
    """The engine work tree differs from its commit in tracked files (§91 run records): development and
    evaluation runs start only from a committed engine."""

    exit_code = 9


class SchemaError(GmaError):
    """An output table does not match its column schema."""

    exit_code = 8


class NotImplementedInBuild(GmaError):
    """The requested function is not implemented in this build."""

    exit_code = 9


ASSAY_PACK_MISSING = ("Hyb/Amp assay pack is not installed. Request it via GitHub Issues: "
                      "https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).")


class AssayPackError(GmaError):
    """Hyb or Amp analysis without the assay pack (2.2.1): the Hyb and Amp design files, the spike-in
    reference and the v1 Amp QC BED are not in the public release and are given on request. The message
    starts with ASSAY_PACK_MISSING. A pack that is present but differs from the pin is a ResourceError."""

    exit_code = 10
