#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
exec 9>"$HOME/.ldl_simulation_matched_launcher.lock"
if ! flock -n 9; then
  echo 'Another matched LDL launcher is already running. No second run started.'
  exit 1
fi
on_exit() {
  code=$?
  printf '%s\n' "$code" > launcher_exit_code.txt
  echo "Launcher exited with status $code at $(date -u). See batch.log and logs/."
}
trap on_exit EXIT
rm -f launcher_exit_code.txt
echo 'SETUP: preparing Python and pinned R packages'
bash setup.sh
source .venv/bin/activate
echo 'PREFLIGHT/FITTING: recovering saved inputs and running sequentially'
python pipeline.py run
