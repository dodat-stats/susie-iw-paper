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
    atomic_json(p/'summary.json',{'status':'converged','method':'SER','n_cs':0,'L_true':2})
    row,_,_=evaluate_saved(p,tr,np.eye(2),full)
    assert row['scored'] and row['cs_power']==0 and row['cs_coverage'] is None and row['n_causal_total']==2
    atomic_json(p/'credible_sets.json',{'sets':[[0]],'study_sets':[[0]]})
    atomic_json(p/'summary.json',{'status':'nonconverged','method':'SER','n_cs':1,'L_true':2})
    row,_,_=evaluate_saved(p,tr,np.eye(2),full)
    assert row['cs_power']==.5 and row['covered_causal']==1 and row['covered_cs']==1
rows=[]
for task,L,hits,ncs in [(1,1,1,1),(2,5,1,1),(3,2,0,0)]:
    for panel in panels():
        for method in config()['methods']:
            rows.append(dict(task=task,h2=.001,panel=panel,method=method,L_true=L,region=task,length_mb=1,
                scored=True,status='converged' if task==3 else 'nonconverged',
                n_cs=ncs,covered_cs=ncs,covered_causal=hits,elapsed_seconds=1.,niter=0 if task==3 else 100))
df=pd.DataFrame(rows);cohort=matched(df,config()['methods']);r,w=bootstrap_weights(cohort)
summary=performance(cohort,['method'],r,w)
np.testing.assert_allclose(summary.loc[summary.metric.eq('cs_power'),'estimate'],2/8)
rt=runtime(df,['method']);assert rt.n_converged.eq(6).all() and rt.n_nonconverged.eq(12).all()
np.testing.assert_allclose(rt.nonconvergence_fraction_of_fitted,2/3)
df.loc[0,['status','scored']]=['error',False]
assert set(matched(df,config()['methods']).task)=={2,3}
counts=pd.DataFrame([dict(method='IW',status='converged',elapsed_seconds=1.,niter=3,total_iw_iterations=21),
                     dict(method='SER',status='converged',elapsed_seconds=.1,niter=2,total_iw_iterations=None)])
rt=runtime(counts,['method']).set_index('method')
assert rt.loc['IW','total_iterations']==21 and rt.loc['IW','median_selected_iterations']==3
assert rt.loc['SER','total_iterations']==2
print('PASS: zero-set SER contributes zero power, full causal denominators, nonconverged fits scored, pooled counting and paired trajectory matching.')
