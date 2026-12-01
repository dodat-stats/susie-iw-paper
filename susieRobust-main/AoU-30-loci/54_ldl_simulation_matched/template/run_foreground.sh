#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# Hold a separate setup/queue lock so concurrent launches cannot install into the same R library.
exec 9>"$HOME/.ldl_simulation_matched_launcher.lock"
if ! flock -n 9; then echo 'Another matched LDL launcher is running; use the sequential queue.'; exit 1; fi
trap 'echo "Launcher exited with status $? at $(date -u). See batch.log and logs/."' EXIT
bash setup.sh
python3 pipeline.py run
