import sys,tempfile,json,subprocess,os
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import submit_pipeline as s
result=subprocess.run([sys.executable,str(Path(s.__file__)),'--dry-run'],capture_output=True,text=True,check=True)
commands=[x for x in result.stdout.splitlines() if x.startswith('sbatch ')]
assert len(commands)==4
assert '--array=' in commands[0] and '%30' in commands[0]
assert '--array=' in commands[2] and '%30' in commands[2]
assert '--dependency=' not in commands[0] and all('--dependency=afterany:' in x for x in commands[1:])
assert 'reference_size locus' in commands[0] and 'divergence locus' in commands[2]
for args,throttle in [(['--concurrency','32'],30),(['--concurrency','16'],16),(['--concurrency','32','--ids','1-3'],3)]:
 result=subprocess.run([sys.executable,str(Path(s.__file__)),'--dry-run',*args],capture_output=True,text=True,check=True)
 arrays=[x for x in result.stdout.splitlines() if '--array=' in x]
 assert len(arrays)==2 and all(f'%{throttle} ' in x for x in arrays)
for concurrency in ['0','33']:
 result=subprocess.run([sys.executable,str(Path(s.__file__)),'--dry-run','--concurrency',concurrency],capture_output=True,text=True)
 assert result.returncode!=0 and 'Concurrency must be 1–32' in result.stderr
with tempfile.TemporaryDirectory() as tmp:
 f=Path(tmp)/'submissions.json';f.write_text(json.dumps({'jobs':[{'state':'submitted','job_id':'123'}]}))
 with patch.object(s.subprocess,'run',return_value=subprocess.CompletedProcess([],0,stdout='123_[10-30%30]\n123_4\n',stderr='')):
  try:s.check_previous(f)
  except RuntimeError as e:assert 'overlapping' in str(e)
  else:raise AssertionError('Overlapping submission accepted')
 with patch.object(s.subprocess,'run',return_value=subprocess.CompletedProcess([],0,stdout='',stderr='')):s.check_previous(f)
print('PASS: default/explicit concurrency 32 (30 available loci), smaller overrides/subsets, invalid caps rejected, sequential arrays/reports, live-job overlap rejection.')
