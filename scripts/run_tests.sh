#!/usr/bin/env bash
# Run ruff and pytest in the GMA environment.
#
# Usage: scripts/run_tests.sh [pytest arguments]
#   e.g. scripts/run_tests.sh tests/unit
#        scripts/run_tests.sh -m "not regression"
#
# Environment:
#   GMA_V2_ENV              conda prefix of the GMA environment (default: the active environment,
#                           CONDA_PREFIX)
#   GMA_V2_RESOURCES        resource root with the pinned DB bundles (tests that need it are skipped
#                           when unset)
#   GMA_V2_TEST_TMP         parent of pytest temporary folders, outside the source tree (default:
#                           ${TMPDIR:-/tmp}/gma_v2_pytest)
#   GMA_V2_REGRESSION_ROOT  development-set lists outside git (regression tests
#                           are skipped when unset)
# No tool cache is written into the source tree (ruff --no-cache, pytest -p no:cacheprovider).
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GMA_V2_ENV="${GMA_V2_ENV:-${CONDA_PREFIX:-}}"
if [[ -z "${GMA_V2_ENV}" ]]; then
  echo "ERROR: set GMA_V2_ENV to the conda prefix of the GMA environment (or activate it)" >&2
  exit 2
fi
GMA_V2_TEST_TMP="${GMA_V2_TEST_TMP:-${TMPDIR:-/tmp}/gma_v2_pytest}"
export PATH="${GMA_V2_ENV}/bin:${PATH}"
export PYTHONDONTWRITEBYTECODE=1

if [[ "$(command -v python)" != "${GMA_V2_ENV}/bin/python" ]]; then
  echo "ERROR: python is not from ${GMA_V2_ENV}" >&2
  exit 2
fi

mkdir -p "${GMA_V2_TEST_TMP}"
# A new, unique basetemp per invocation: pytest removes an existing basetemp,
# so never point it at a folder that already exists.
BASETEMP="${GMA_V2_TEST_TMP}/run_$(date -u +%Y%m%dT%H%M%SZ)_$$"

cd "${REPO}"
DIRTY=""
[[ -n "$(git status --porcelain 2> /dev/null)" ]] && DIRTY=", dirty"
echo "== repo: ${REPO} ($(git rev-parse HEAD 2> /dev/null || echo 'no git')${DIRTY})"
echo "== env: ${GMA_V2_ENV}"
echo "== resources: ${GMA_V2_RESOURCES:-not set (resource tests are skipped)}"
echo "== ruff $(ruff --version | cut -d' ' -f2)"
ruff check --no-cache .
echo "== pytest (basetemp ${BASETEMP})"
python -m pytest -p no:cacheprovider --basetemp="${BASETEMP}" "$@"
