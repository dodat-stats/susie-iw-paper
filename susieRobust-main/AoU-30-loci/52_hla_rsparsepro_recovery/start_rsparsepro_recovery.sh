#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
exec 9>.rp-recovery-launch.lock
flock -n 9 || { echo 'Another recovery launch is in progress.'; exit 1; }
python3 resource_guard.py
python3 resume_hla_rsparsepro.py prepare
mkdir -p logs
nohup python3 -u resume_hla_rsparsepro.py run >> rsparsepro_recovery.log 2>&1 < /dev/null 9>&- &
pid=$!
printf '%s\n' "$pid" > rsparsepro_recovery.pid
sleep 2
if ! kill -0 "$pid" 2>/dev/null; then tail -n 50 rsparsepro_recovery.log; exit 1; fi
echo "Started RSparsePro-only recovery (PID $pid). Keep this app running."
echo 'Progress: python3 run_overnight.py status'
echo 'Log: tail -f rsparsepro_recovery.log'
echo 'Resume with this same recovery command; completed RSparsePro cases are reused.'
