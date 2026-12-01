#!/bin/bash
_rcc_activate() {
    local bundle_dir
    bundle_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    if type module >/dev/null 2>&1; then
        module load python/3.11.9 || return
        module load R/4.3.1 || return
        if ! command -v gsl-config >/dev/null 2>&1; then module load gsl || return; fi
    fi
    export RCC_R_LIBRARY="$bundle_dir/r-library"
    export R_LIBS_USER="$RCC_R_LIBRARY"
    export MPLCONFIGDIR="$bundle_dir/.mpl-cache"
    export PYTHONNOUSERSITE=1
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    if [ -f "$bundle_dir/.venv/bin/activate" ]; then source "$bundle_dir/.venv/bin/activate"; fi
}
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    _rcc_activate || return
    if [ ! -f "$RCC_R_LIBRARY/../.environment/setup_complete.json" ]; then
        echo 'Run bash setup.sh successfully before submitting jobs.' >&2; return 1
    fi
    return
fi
set -euo pipefail
cd "$(dirname "$0")"
_rcc_activate
python3 -c 'import sys; assert (3,11)<=sys.version_info[:2]<(3,13), "Use Python 3.11 or 3.12"'
if [ ! -f .venv/bin/activate ]; then python3 -m venv .venv; fi
source .venv/bin/activate
python -m pip install --no-cache-dir -r requirements.txt
python -m pip check
python verify_bundle.py
Rscript --vanilla setup_R.R
Rscript --vanilla setup_R.R --record-only
python - <<'PY'
from common import BASE,environment,read,atomic_json
p=BASE/'.environment/python.json';v=environment()
if p.exists() and read(p)!=v:raise RuntimeError('Python environment changed')
atomic_json(p,v)
print(v)
PY
python tests/test_design.py
python tests/test_filtering.py
python tests/test_analysis.py
python tests/test_storage.py
python tests/test_submission.py
Rscript --vanilla tests/test_carma.R
Rscript --vanilla tests/test_models.R
python -c "from common import atomic_json,BASE; atomic_json(BASE/'.environment/setup_complete.json',{'passed':True})"
printf '\nSetup passed. Next: source setup.sh --activate; python submit_pipeline.py --dry-run\n'
