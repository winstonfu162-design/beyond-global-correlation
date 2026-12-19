#!/usr/bin/env bash
# Rebuild in an ignored directory; never modify the archived code or original inputs.
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="$ROOT/.work"
if [[ -e "$WORK" ]]; then
  echo "Working directory exists: $WORK. Move it aside or use manual resume commands in README." >&2
  exit 2
fi
mkdir -p "$WORK"
cp -a "$ROOT/reconstruction" "$WORK/reconstruction"
cd "$WORK/reconstruction"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python upstream/check_bundle.py
# Only --core-only and --cache PATH are appropriate in this complete wrapper.
python upstream/rebuild.py "$@"
python m6/build_figures.py
python "$ROOT/scripts/check_primary_bootstrap.py" --analysis-root "$PWD"
python "$ROOT/scripts/export_tables.py" --analysis-root "$PWD" --out "$WORK/tables"
python "$ROOT/scripts/verify_outputs.py" --tables "$WORK/tables" --figure-dir "$PWD/m6/submission"
