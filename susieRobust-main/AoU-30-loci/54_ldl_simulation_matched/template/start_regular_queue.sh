#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
for d in ldl19_sim_matched ldl_apoe30_sim_matched ldl_apob30_sim_matched; do
  test -f "$d/run_foreground.sh" || { echo "Unzip all three regular-machine bundles here first: missing $d"; exit 1; }
done
if [ "${1:-}" != --foreground ]; then
  nohup bash ldl19_sim_matched/start_regular_queue.sh --foreground >> ldl_matched_queue.log 2>&1 < /dev/null &
  echo "Started sequential queue PID $!. Follow: tail -f ldl_matched_queue.log";exit 0
fi
exec 8>"$HOME/.ldl_simulation_matched_queue.lock"
flock -n 8 || { echo 'A queue is already running';exit 1; }
overall=0
for d in ldl19_sim_matched ldl_apoe30_sim_matched ldl_apob30_sim_matched; do
  echo "$(date -u) START $d"
  if bash "$d/run_foreground.sh" >> "$d/batch.log" 2>&1; then
    echo "$(date -u) COMPLETE $d"
  else
    echo "$(date -u) NEEDS INSPECTION $d; see $d/batch.log";overall=1
  fi
done
exit "$overall"
