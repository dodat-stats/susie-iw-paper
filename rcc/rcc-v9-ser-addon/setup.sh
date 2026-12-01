#!/bin/bash
# Reuse the original v9 environment rather than reinstalling/upgrading packages.
_addon_load_modules() {
    if type module >/dev/null 2>&1; then
        module load python/3.11.9 || return
        module load R/4.3.1 || return
    fi
}
_addon_activate() {
    local addon_dir source_dir
    addon_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    _addon_load_modules || return
    source_dir="$(cd "$addon_dir" && python3 source_data.py --locate-only)" || return
    if [ ! -f "$source_dir/.venv/bin/activate" ] || [ ! -f "$source_dir/.environment/r.json" ]; then
        echo "Original v9 environment not found: $source_dir" >&2; return 1
    fi
    export RCC_SOURCE_BUNDLE="$source_dir"
    export RCC_R_LIBRARY="$source_dir/r-library" R_LIBS_USER="$source_dir/r-library"
    export MPLCONFIGDIR="${TMPDIR:-/tmp}/rcc-v9-ser-${USER:-user}-mpl" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    source "$source_dir/.venv/bin/activate"
}
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    _addon_activate || return
    return
fi
set -euo pipefail
cd "$(dirname "$0")"
# Even --locate-only imports common.py, which needs modern Python. Load the
# modules before the first Python invocation, including explicit parent setup.
_addon_load_modules
if [ $# -gt 0 ]; then python3 source_data.py --parent "$1" --locate-only; fi
_addon_activate
python verify_bundle.py
python source_data.py
Rscript --vanilla -e 'source("r_environment.R");check_r_environment()'
python tests/test_contract.py
python tests/test_storage.py
python tests/test_source.py
python tests/test_filtering.py
python tests/test_reporting.py
python tests/test_submission.py
python tests/test_setup.py
python tests/test_freeze.py
Rscript --vanilla tests/test_ser.R
printf '\nSetup passed. Next: source setup.sh --activate; python submit_pipeline.py --dry-run\n'
