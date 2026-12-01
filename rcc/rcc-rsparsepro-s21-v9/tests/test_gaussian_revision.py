"""Regression: same seeds/causal sets/noise; Experiment 2 is unchanged."""
import sys,json
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE))
from common import config,task_map,association_seeds
from causal_sampling import sample_causals
from fit import simulate_associations
ledger=json.loads((BASE/'tests/original_seed_ledger.json').read_text())
old={(r['region'],r['draw'],r['design'],r['L_true'],r['h2']):(r['architecture_seed'],r['noise_seed']) for r in ledger}
assert len(old)==500
for t in task_map():
    assert association_seeds(t,.005)==old[(t['region'],t['draw'],t['design'],t['L_true'],.005)]
R=.35**abs(np.arange(40)[:,None]-np.arange(40));values,vectors=np.linalg.eigh(R)
for design in ['low','correlated','unrestricted']:
 for L in [2,3]:
  for seed in range(12):
   x=simulate_associations(R,values,vectors,L,.005,seed,seed+100,design)
   # Original algorithm, evaluated on the same inputs. Only the effect rule differs.
   rng=np.random.default_rng(seed)
   causal,attempt=sample_causals(R,L,rng,design,config()['simulation']['causal_rejection_max_attempts'])
   relative=np.ones(L) if design!='unrestricted' else rng.standard_normal(L)
   a=np.zeros(40);a[causal]=relative
   q=float(np.einsum('i,ij,j->',a,R,a,optimize=False))
   beta=a*np.sqrt(.005/(.995*q))
   noise=np.einsum('ij,j->i',vectors,np.sqrt(values/200000)*np.random.default_rng(seed+100).standard_normal(40),optimize=False)
   v=np.einsum('ij,j->i',R,beta,optimize=False)+noise
   np.testing.assert_array_equal(x['causal'],causal)
   assert x['causal_sampling_attempts']==attempt
   np.testing.assert_array_equal(x['noise'],noise)
   if design=='unrestricted':
    for name,old_value in [('normal_effects',relative),('beta',beta),('v',v),('Z',np.sqrt(200000)*v)]:
     np.testing.assert_array_equal(x[name],old_value)
   else:
    assert not np.array_equal(x['normal_effects'],relative)
print('PASS: all 500 saved seeds preserved; original causal sets/noise preserved; Experiment 2 arrays identical; only Experiment 1 relative effects change.')
