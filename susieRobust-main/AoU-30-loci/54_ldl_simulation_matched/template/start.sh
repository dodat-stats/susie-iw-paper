#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
mkdir -p logs
# Setup and initialization happen in the background too. Status/log show any failure.
nohup bash run_foreground.sh >> batch.log 2>&1 < /dev/null &
echo "Started launcher PID $!. Keep the app running."
echo "Progress: tail -f batch.log"
echo "Status: python3 pipeline.py status"
