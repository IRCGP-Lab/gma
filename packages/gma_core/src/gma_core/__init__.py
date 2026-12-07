"""GMA v2 shared engine (gma-core).

The assay wrappers (gmawgs, gmahyb, gmaamp) pass an assay profile to the
common CLI in gma_core.cli.
"""

from __future__ import annotations

__version__ = "2.2.1"

# Release candidate of v2.0 (§96 C): not a development build. Output columns that are not implemented
# (v2.1) or not reported in a mode carry NOT_REPORTED ('N/A'); the run manifest lists them
# (unimplemented_columns, not_applicable_columns). run_manifest.json keeps the keys development_build
# (false) and development_value (null) of schema gma.run_manifest.v1 and adds build_status.
BUILD_STATUS = "release"
DEVELOPMENT_BUILD = False
NOT_REPORTED = "N/A"
