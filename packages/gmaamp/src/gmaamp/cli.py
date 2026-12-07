"""Entry point of the gmaamp command."""

from __future__ import annotations

import sys
from collections.abc import Sequence

import gmaamp
from gma_core.cli import main as core_main


def main(argv: Sequence[str] | None = None) -> int:
    return core_main(argv, wrapper=gmaamp)


if __name__ == "__main__":
    sys.exit(main())
