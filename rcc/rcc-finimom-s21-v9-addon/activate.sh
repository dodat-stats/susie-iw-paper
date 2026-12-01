#!/bin/bash
# Source this file with the absolute original bundle path as its first argument.
_finimom_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export FINIMOM_BASE="$(cd "${1:-$_finimom_root/../rcc-carma-s21-v9}" && pwd)"
source "$FINIMOM_BASE/setup.sh" --activate || return
export R_LIBS_USER="$_finimom_root/r-library:$FINIMOM_BASE/r-library"
export MPLCONFIGDIR="$_finimom_root/.mpl-cache"
export RCC_EXPERIMENT=reference_size
unset RCC_REGION_SCRATCH RCC_REGION_ID RCC_TASK_SCRATCH RCC_ARCHIVE_TASK RCC_ARCHIVE_LEASE RCC_RESULTS_ROOT
