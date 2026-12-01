#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
# A separate launcher lock prevents double-clicks from starting two supervisors.
exec 9>.launch.lock
flock -n 9 || { echo 'Another launch is in progress.'; exit 1; }
python3 run_overnight.py init "$@"
mkdir -p logs
nohup python3 -u run_overnight.py run >> overnight.log 2>&1 < /dev/null 9>&- &
pid=$!
printf '%s\n' "$pid" > overnight.pid
sleep 2
if ! kill -0 "$pid" 2>/dev/null; then
  tail -n 30 overnight.log
  exit 1
fi
echo "Started sequential batch (PID $pid). Closing this terminal will not stop it."
echo 'Keep the Hail/Spark app running. Do not launch another analysis on this machine.'
echo 'Progress: python3 run_overnight.py status'
echo 'Live log: tail -f overnight.log'
echo 'To resume after interruption, run this same start_overnight.sh command.'
