"""Test missing-causal denominators, native/filtered sets and archive integrity."""
import json,sys,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import addon
from summarize import performance

full=pd.DataFrame(dict(variant_index=range(5),causal=[1,0,1,0,1]))
panel=pd.DataFrame(dict(study_variant_index=[0,1,3,4]))
R=np.eye(4);R[0,1]=R[1,0]=.7
summary=dict(L_true=3,task=1,panel='ref_250')
row,details=addon.score(summary,[[0,1],[1,2],[3]],np.array([.4,.5,.1,.9]),R,panel,full)
assert row['n_causal_total']==3 and row['n_causal_missing']==1
assert row['n_cs']==3 and row['covered_cs']==2 and row['covered_causal']==2
assert row['purity05_n_cs']==2 and row['purity05_covered_causal']==2
assert details[2]['variant_indices']==[4]
for bad in [[[4]],[[0,0]],[[]]]:
    try:addon.score(summary,bad,np.ones(4)*.5,R,panel,full)
    except ValueError:pass
    else:raise AssertionError('Invalid CS accepted')
with tempfile.TemporaryDirectory() as d:
    addon.OUTPUT=Path(d)/'outputs';src=Path(d)/'fit';src.mkdir()
    addon.write(src/'evaluation.json',dict(binding='test',row=summary))
    (src/'result.rds').write_bytes(b'fixture, not R data')
    addon.save_result(src,1,'ref_250')
    assert addon.completed(1,'ref_250','test')
    try:addon.read_result(addon.result_path(1,'ref_250'),'wrong')
    except RuntimeError:pass
    else:raise AssertionError('Wrong binding accepted')
    with addon.result_path(1,'ref_250').open('ab') as f:f.write(b'corrupt')
    try:addon.completed(1,'ref_250','test')
    except RuntimeError:pass
    else:raise AssertionError('Corruption accepted')
# Bootstrap estimands aggregate counts, not per-draw coverage proportions.
f=pd.DataFrame([dict(region=1,task=1,panel='in_sample',method='FiniMOM',L_true=3,n_cs=1,covered_cs=1,covered_causal=1,elapsed_seconds=2),
                dict(region=2,task=2,panel='in_sample',method='FiniMOM',L_true=3,n_cs=3,covered_cs=1,covered_causal=1,elapsed_seconds=4)])
s=performance(f).iloc[0]
assert s.coverage==.5 and s.power==1/3 and s.mean_seconds==3
print('Scoring, bootstrap, identity and archive-integrity checks passed')
