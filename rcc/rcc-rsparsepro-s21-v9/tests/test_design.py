"""S2.1 design, conditional causal sampling, PVE, and seed pairing."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from common import config,task_map,attempts_per_task,association_seeds,panels
from fit import simulate_associations
from causal_sampling import qualifies,sample_causals
c=config();tasks=task_map()
assert len(tasks)==500 and sum(attempts_per_task(t) for t in tasks)==4000
for e,n,f in [(1,400,1600),(2,100,2400)]:
    ts=[t for t in tasks if t['si_experiment']==e]
    assert len(ts)==n and sum(attempts_per_task(t) for t in ts)==f
assert len({association_seeds(t,.005) for t in tasks})==500
assert all(len(panels(t))==(1 if t['si_experiment']==1 else 6) for t in tasks)
R=.35**abs(np.arange(40)[:,None]-np.arange(40));values,vectors=np.linalg.eigh(R)
for L in [2,3]:
    for design in ['low','correlated','unrestricted']:
        for seed in range(12):
            x=simulate_associations(R,values,vectors,L,.005,seed,seed+100,design)
            assert qualifies(R,x['causal'],design)
            np.testing.assert_allclose(x['realized_h2'],.005,rtol=1e-12)
            rng=np.random.default_rng(seed)
            sampled,_=sample_causals(R,L,rng,design,c['simulation']['causal_rejection_max_attempts'])
            np.testing.assert_array_equal(x['causal'],sampled)
            np.testing.assert_array_equal(x['normal_effects'],rng.standard_normal(L))
            np.testing.assert_allclose(x['v'],R@x['beta']+x['noise'])
            np.testing.assert_allclose(x['Z'],np.sqrt(200000)*x['v'])
try:sample_causals(np.eye(5),3,np.random.default_rng(7),'correlated',5)
except RuntimeError as e:assert 'feasible_example=None' in str(e)
else:raise AssertionError('Impossible causal architecture silently substituted')
print('PASS: 500 datasets/4000 fits, independent design seeds, conditional correlations, Gaussian effects in both experiments, exact PVE, no silent architecture substitution.')
