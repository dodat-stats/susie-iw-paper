import sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np,pandas as pd
from common import atomic_json
from report import evaluate_saved
R=np.array([[1,.1],[.1,1.]])
with tempfile.TemporaryDirectory() as tmp:
 d=Path(tmp);pd.DataFrame({'variant_index':[0,1],'pip':[.5,.5]}).to_csv(d/'pip.tsv',sep='\t',index=False)
 tr=pd.DataFrame({'variant_index':[0,1],'causal':[1,0]})
 atomic_json(d/'credible_sets.json',{'sets':[[0,1]]})
 for m,expected in [('RSS',0),('IW',0),('IW100',0),('RSparsePro',1)]:
  atomic_json(d/'summary.json',dict(method=m,status='nonconverged',n_cs=1))
  row,pip,sets=evaluate_saved(d,tr,R)
  assert row['scored'] and row['n_cs']==expected and row['cs_power']==expected
  assert row['cs_coverage']==(1 if expected else None)
print('PASS: valid nonconverged fits scored, zero-CS power=0/coverage undefined, native RSparsePro sets retained without extra purity filter.')
from report import aggregate
from analysis import matched_cohort,bootstrap_weights,performance
from common import config,panels
rows=[]
# Unequal L and duplicated causal hits across CSs distinguish all three estimands.
for task,L,ncs,covered,hits in [(1,1,2,2,1),(2,5,1,1,1),(3,2,0,0,0)]:
 for panel in panels():
  for method in config()['methods']:
   rows.append(dict(task=task,h2=.001,panel=panel,method=method,L_true=L,region=task,length_mb=1,
     status='nonconverged' if method=='RSS' else 'converged',scored=True,
     n_cs=ncs,covered_cs=covered,covered_causal=hits,cs_power=hits/L))
df=pd.DataFrame(rows);a=aggregate(df,['panel','method'])
np.testing.assert_allclose(a.cs_power,2/8);np.testing.assert_allclose(a.cs_coverage,1)
m,keys=matched_cohort(df);assert len(keys)==3
regions,weights=bootstrap_weights(m);tab=performance(m,['panel','method'],regions,weights)
np.testing.assert_allclose(tab[tab.metric.eq('cs_power')].estimate,2/8)
# A missing/error method removes the whole task/h2 trajectory, across all panels.
df.loc[(df.task==2)&df.method.eq('RSS')&df.panel.eq('in_sample'),'scored']=False
df.loc[(df.task==2)&df.method.eq('RSS')&df.panel.eq('in_sample'),'status']='error'
m,keys=matched_cohort(df);assert set(keys.task)=={1,3} and m.L_true.sum()>0
assert len(m)==2*len(panels())*len(config()['methods'])
print('PASS: pooled distinct-causal power (not per-dataset or valid-CS averaging), zero-CS denominators, paired bootstrap, complete method/LD matching, nonconvergence retained.')
# A valid weak-signal experiment may return no sets anywhere. Still produce a
# clear zero-count histogram and readable CSV headers rather than omitting it.
from report import histograms
empty=pd.DataFrame(columns=['task','h2','panel','method','retained','size'])
with tempfile.TemporaryDirectory() as tmp:
 histograms(empty,Path(tmp))
 assert (Path(tmp)/'credible_set_size_histograms.pdf').exists()
 counts=pd.read_csv(Path(tmp)/'credible_set_size_histogram_counts.csv')
 assert len(counts)>0 and counts.n_cs.eq(0).all()
print('PASS: zero-CS reports retain explicit zero histogram counts and output files.')
