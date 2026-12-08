#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [ -f launcher_exit_code.txt ]; then
  echo "Last launcher exit code: $(cat launcher_exit_code.txt) (0 = success)"
fi
if [ -f state.json ] || [ -f reports/completion.json ]; then
  python3 - <<'PY'
import json
from pathlib import Path
for p in [Path('state.json'),Path('reports/completion.json')]:
    if p.exists(): print(str(p)+'\n'+json.dumps(json.loads(p.read_text()),indent=2))
PY
else
  echo 'No pipeline status yet; setup may still be running. See the log below.'
fi
tail -n 15 batch.log 2>/dev/null || true
