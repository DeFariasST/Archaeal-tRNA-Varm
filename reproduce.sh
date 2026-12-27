#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c inputs.sha256
mkdir -p results network/results
python3 network/scripts/export.py
python3 scripts/audit.py
python3 scripts/check.py
python3 scripts/sensitivity.py
python3 scripts/figure9.py
sha256sum --quiet -c outputs.sha256
if [[ ${1:-} != --quick ]]; then python3 scripts/replay.py; fi
echo 'All requested checks passed.'
