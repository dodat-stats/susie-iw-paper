#!/bin/bash
set -euo pipefail
source ./setup.sh --activate
case "$1" in
    locus)
        task="$SLURM_ARRAY_TASK_ID"
        if [ "$task" -le 30 ]; then export RCC_EXPERIMENT=reference_size; region="$task"
        else export RCC_EXPERIMENT=divergence; region="$((task-30))"; fi
        printf 'Started %s job=%s experiment=%s region=%s\n' "$(date -u)" "${SLURM_JOB_ID:-local}" "$RCC_EXPERIMENT" "$region"
        python -u locus.py --region "$region"
        ;;
    report) export RCC_EXPERIMENT="$2"; python -u report.py ;;
    *) echo 'Unknown stage' >&2; exit 2 ;;
esac
