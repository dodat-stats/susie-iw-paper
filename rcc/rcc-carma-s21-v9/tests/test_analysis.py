"""Complete paired trajectories and original-causal denominators."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np,pandas as pd
from common import config,task_spec,panels
from analysis import matched_cohort,performance
rows=[]
for task in [1,2,5]:
    t=task_spec(task)
    for panel in panels(t):
        for method in config()['methods']:
            rows.append({**t,'h2':.005,'panel':panel,'method':method,'status':'budget_exhausted' if method=='CARMA' else 'nonconverged',
                'scored':True,'n_cs':2,'covered_cs':1,'covered_causal':1,'n_causal_available':3})
df=pd.DataFrame(rows);kept,keys=matched_cohort(df)
assert len(keys)==3 and len(kept)==72
kept,keys=matched_cohort(df.iloc[:-1]);assert set(keys.task)=={1,2} and len(kept)==48
errored=df.copy();errored.loc[0,['status','scored']]=['error',False]
kept,keys=matched_cohort(errored);assert set(keys.task)=={2,5}
g=df[df.task.isin([1,2]) & df.method.eq('RSS') & df.panel.eq('in_sample')].copy()
g.loc[g.task.eq(1),['n_cs','covered_cs','covered_causal']]=[1,1,1]
g.loc[g.task.eq(2),['n_cs','covered_cs','covered_causal']]=[3,1,2]
table=performance(g,['method'],np.array([1]),np.ones((10,1),dtype=int)).set_index('metric')
assert table.loc['cs_coverage','estimate']==.5 and table.loc['cs_power','estimate']==.5
g['n_cs']=0;g['covered_cs']=0;g['covered_causal']=0
table=performance(g,['method'],np.array([1]),np.ones((10,1),dtype=int)).set_index('metric')
assert np.isnan(table.loc['cs_coverage','estimate']) and table.loc['cs_power','estimate']==0
print('PASS: complete six-panel trajectories, valid nonconvergence, pooled ratios and no-CS handling.')
