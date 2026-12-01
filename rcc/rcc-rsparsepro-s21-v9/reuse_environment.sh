#!/bin/bash
# Validate and reuse a completed bundle's environment without installing packages.
set -euo pipefail
new_bundle="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
old_bundle="$(cd "${1:?Usage: bash reuse_environment.sh /path/to/previous/bundle}" && pwd)"
if [[ "$new_bundle" == "$old_bundle" ]]; then echo 'Source must be the original bundle.' >&2; exit 1; fi
export S21_REUSE_OLD="$old_bundle" S21_REUSE_NEW="$new_bundle"
source "$old_bundle/setup.sh" --activate
cd "$new_bundle"
python - <<'PY'
import os,json
from pathlib import Path
from common import environment
old=Path(os.environ['S21_REUSE_OLD']);new=Path(os.environ['S21_REUSE_NEW'])
for name in ['requirements.txt','packages/provenance.json']:
    if (old/name).read_bytes()!=(new/name).read_bytes():raise SystemExit('Source versions differ: '+name)
if json.loads((old/'config.json').read_text())['fitting']!=json.loads((new/'config.json').read_text())['fitting']:
    raise SystemExit('Fitting configurations differ')
if environment()!=json.loads((old/'.environment/python.json').read_text()):raise SystemExit('Old Python environment changed')
for name in ['.venv/bin/python','r-library',' .environment/r.json'.strip()]:
    if not (old/name).exists():raise SystemExit('Missing original environment: '+name)
for name in ['python.json','r.json']:
    p=new/'.environment'/name
    if p.exists() and json.loads(p.read_text())!=json.loads((old/'.environment'/name).read_text()):
        raise SystemExit('Existing new environment record differs: '+name)
print('PASS: original Python environment and pinned source/configuration match.')
PY
Rscript --vanilla - <<'RS'
.libPaths(c(Sys.getenv('RCC_R_LIBRARY'),.libPaths()))
source('r_environment.R')
expected <- jsonlite::fromJSON(file.path(Sys.getenv('S21_REUSE_OLD'),'.environment','r.json'),simplifyVector=FALSE)
stopifnot(identical(r_environment(),expected))
cat('PASS: original R/package versions and fitted-function hashes match.\n')
RS
python - <<'PY'
import os,json,shutil,time
from pathlib import Path
old=Path(os.environ['S21_REUSE_OLD']);new=Path(os.environ['S21_REUSE_NEW'])
# Do not swap environments after production has begun.
roots=[new/'results']
if os.environ.get('RCC_RESULTS_ROOT'):roots.append(Path(os.environ['RCC_RESULTS_ROOT']))
run=json.loads((new/'config.json').read_text())['run_id']
for root in roots:
    for p in root.glob(run+'*/specification.json'):
        raise SystemExit('Production specification already exists; do not replace its environment: '+str(p))
for name in ['.venv','r-library']:
    dest=new/name;source=old/name
    if dest.is_symlink() and dest.resolve()==source.resolve():continue
    if dest.exists() or dest.is_symlink():
        backup=new/(name+'.before-reuse-'+str(time.time_ns()))
        dest.rename(backup);print('Preserved partial setup:',backup)
    dest.symlink_to(source,target_is_directory=True)
(new/'.environment').mkdir(exist_ok=True)
for name in ['python.json','r.json']:
    dest=new/'.environment'/name
    if not dest.exists():shutil.copy2(old/'.environment'/name,dest)
print('Reusing original environments; no packages installed or old files modified.')
PY
source "$new_bundle/setup.sh" --activate
python tests/test_design.py
python tests/test_gaussian_revision.py
printf '\nReady. Run: source setup.sh --activate; python submit_pipeline.py --dry-run; python submit_pipeline.py\n'
