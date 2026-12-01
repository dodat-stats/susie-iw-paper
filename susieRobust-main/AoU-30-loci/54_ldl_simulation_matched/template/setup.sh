#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
export MAKEFLAGS=-j1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs
python3 -c 'import numpy,pandas,scipy,google.cloud.storage'
# RcppParallel on fresh apps needs cmake. Existing installations remain untouched.
if ! command -v cmake >/dev/null 2>&1; then
  python3 -m pip install --user 'cmake>=3.5'
fi
Rscript setup_R.R 2>&1 | tee logs/setup_R.log
Rscript environment.R record
