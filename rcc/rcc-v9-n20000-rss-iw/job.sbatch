#!/bin/bash
set -euo pipefail
export RCC_EXPERIMENT="$1"
source ./setup.sh --activate
printf 'Started %s on %s; job=%s experiment=%s locus=%s\n' "$(date -u)" "$(hostname)" "${SLURM_JOB_ID:-local}" "$RCC_EXPERIMENT" "${SLURM_ARRAY_TASK_ID:-none}"
case "$2" in
    locus) python -u locus.py --region "$SLURM_ARRAY_TASK_ID" ;;
    report) python -u report.py ;;
    *) echo 'Unknown stage' >&2; exit 2 ;;
esac
