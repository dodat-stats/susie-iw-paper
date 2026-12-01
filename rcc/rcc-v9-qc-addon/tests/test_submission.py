import sys,tempfile,subprocess
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from unittest.mock import patch
from common import atomic_json
from submit_pipeline import commands,locus_ids,check_previous
ids=locus_ids(['reference_size','divergence'])
assert ids==list(range(1,61))
c=commands(['reference_size','divergence'],ids,32,'36:00:00')
assert len(c)==3 and sum('--array=' in a for _,cmd in c for a in cmd)==1
assert any(a.endswith('%32') for a in c[0][1]) and '--time=36:00:00' in c[0][1]
assert '--time=04:00:00' in c[1][1]
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/'submissions.json';atomic_json(p,{'jobs':[{'state':'submitted','job_id':'123'}]})
    with patch('submit_pipeline.subprocess.run',return_value=subprocess.CompletedProcess([],0,'123_1\n','')):
        try:check_previous(p)
        except RuntimeError as exc:assert 'overlapping' in str(exc)
        else:raise AssertionError('Overlapping arrays accepted')
print('PASS: one 60-locus array, total 32-job cap, stage-specific time limit, overlapping submissions blocked.')
