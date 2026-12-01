import sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np,pandas as pd
from common import atomic_json,config,panels
from evaluation import evaluate_saved
from report import matched,runtime
from analysis import bootstrap_weights,performance

with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp);tr=pd.DataFrame({'variant_index':[0,1],'study_variant_index':[0,2],'causal':[1,0]})
    full=pd.DataFrame({'variant_index':[0,1,2],'causal':[1,1,0]})
    pd.DataFrame({'variant_index':[0,1],'study_variant_index':[0,2],'pip':[0.,0.]}).to_csv(p/'pip.tsv',sep='\t',index=False)
    atomic_json(p/'credible_sets.json',{'sets':[],'study_sets':[]})
    atomic_json(p/'summary.json',{'status':'qc_filtered','method':'DENTIST + RSS','n_cs':0,'L_true':2})
    row,_,_=evaluate_saved(p,tr,np.eye(2),full)
    assert row['scored'] and row['cs_power']==0 and row['cs_coverage'] is None and row['n_causal_total']==2
    atomic_json(p/'credible_sets.json',{'sets':[[0],[0]],'study_sets':[[0],[0]]})
    atomic_json(p/'summary.json',{'status':'nonconverged','method':'DENTIST-S + RSS','n_cs':2,'L_true':2})
    row,_,_=evaluate_saved(p,tr,np.eye(2),full)
    assert row['cs_power']==.5 and row['covered_causal']==1 and row['covered_cs']==2
rows=[]
for task,L,hits,ncs in [(1,1,1,2),(2,5,1,1),(3,2,0,0)]:
    for panel in panels():
        for method in config()['methods']:
            rows.append(dict(task=task,h2=.001,panel=panel,method=method,L_true=L,region=task,length_mb=1,
                scored=True,status='qc_filtered' if task==3 else 'nonconverged',
                n_cs=ncs,covered_cs=ncs,covered_causal=hits,elapsed_seconds=1.,niter=0 if task==3 else 100))
df=pd.DataFrame(rows);cohort=matched(df,config()['methods']);r,w=bootstrap_weights(cohort)
summary=performance(cohort,['method'],r,w)
np.testing.assert_allclose(summary.loc[summary.metric.eq('cs_power'),'estimate'],2/8)
rt=runtime(df,['method']);assert rt.n_qc_filtered.eq(6).all() and rt.nonconvergence_fraction_of_fitted.eq(1).all()
df.loc[0,['status','scored']]=['error',False]
assert set(matched(df,config()['methods']).task)=={2,3}
print('PASS: QC-empty results counted as zero power, original denominators, distinct-causal counting, nonconverged fits scored, separate QC/RSS statuses, paired trajectory matching.')
