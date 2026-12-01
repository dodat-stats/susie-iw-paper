#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
for required in susieR_0.16.6.tar.gz susieRobust_0.0.0.9005.tar.gz check_environment.R; do
  [[ -f "$required" ]] || { echo "Missing $required: extract this setup ZIP into the existing ldl_hla64/insample directory."; exit 1; }
done
if ! command -v cmake >/dev/null 2>&1; then
  if [[ ! -x .cmake-tools/cmake/data/bin/cmake ]]; then
    python3 -m pip install --only-binary=:all: --no-deps \
      --target "$PWD/.cmake-tools" 'cmake==3.31.10'
  fi
  export PATH="$PWD/.cmake-tools/cmake/data/bin:$PATH"
fi
cmake --version
Rscript setup_R.R
Rscript check_environment.R
