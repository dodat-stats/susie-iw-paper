#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
export MAKEFLAGS=-j1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs
python3 - <<'PY'
import sys, json, hashlib
from pathlib import Path
if sys.version_info < (3,9):
    raise SystemExit('Python >=3.9 required; use the Python environment on the current AoU app.')
manifest=json.loads(Path('BUNDLE_MANIFEST.json').read_text())
for name, digest in manifest.items():
    if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:
        raise SystemExit('Upload checksum failed: '+name+'; re-extract the original ZIP.')
print('Verified',len(manifest),'bundled files.',flush=True)
PY
# Keep working scientific packages supplied by the app. Install missing packages
# only in a bundle-local environment; do not upgrade the Spark/Hail environment.
if [ ! -x .venv/bin/python ]; then
  python3 -m venv --system-site-packages .venv
fi
source .venv/bin/activate
python - <<'PY'
import importlib, subprocess, sys
for module, package in [('numpy','numpy'), ('pandas','pandas'), ('scipy','scipy'),
                        ('google.cloud.storage','google-cloud-storage')]:
    try:
        importlib.import_module(module)
    except ModuleNotFoundError:
        subprocess.run([sys.executable,'-m','pip','install',package],check=True)
    importlib.import_module(module)
print('Python dependencies ready.',flush=True)
PY
if ! command -v cmake >/dev/null 2>&1; then
  python -m pip install 'cmake>=3.5'
fi
command -v Rscript >/dev/null || { echo 'Rscript is missing: enable R in the AoU app.'; exit 1; }
Rscript setup_R.R 2>&1 | tee logs/setup_R.log
Rscript environment.R record
