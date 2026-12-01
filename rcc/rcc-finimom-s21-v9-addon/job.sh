#!/bin/bash
set -euo pipefail
# Slurm executes a spool copy of this file. Its --chdir option has already
# selected the bundle directory; $0 points to the spool, not the bundle.
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
  cd "$(dirname "$0")"
fi
stage="$1"
source ./activate.sh "$2"
python verify.py
case "$stage" in
  setup)
    Rscript --vanilla setup.R
    Rscript --vanilla tests/test_native.R
    python tests/test_core.py
    python -c 'from addon import connect,freeze; import os; print(freeze(connect(os.environ["FINIMOM_BASE"])))'
    ;;
  locus)
    python -u run_locus.py --base "$FINIMOM_BASE" --region "$SLURM_ARRAY_TASK_ID"
    ;;
  report)
    python -u summarize.py --base "$FINIMOM_BASE"
    ;;
  *) exit 2 ;;
esac
