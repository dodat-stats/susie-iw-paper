"""Production task counts, prior scaling, paired seeds, and exact PVE."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from common import config,task_map,attempts_per_task,association_seeds,panels
from fit import simulate_associations
c=config();tasks=task_map()
assert len(tasks)==100 and sum(attempts_per_task(t) for t in tasks)==2400
assert all(t['si_experiment']==2 and t['L_true']==3 for t in tasks)
assert all(panels(t)==['in_sample','ref_5000','ref_2500','ref_1000','ref_500','ref_250'] for t in tasks)
assert len({association_seeds(t,.005) for t in tasks})==100
assert c['carma']['tau']==.00192073 and c['carma']['tau']==3.84146/(200000*.01)
assert c['carma']['all.iter']==3 and c['carma']['all.inner.iter']==10
assert c['carma']['outlier.switch'] is True and c['fitting']['reference_rss_ridge']==0
assert c['simulation']['causal_sampling_universe']=='all_study_eligible_SNPs_before_reference_filtering'
R=.35**abs(np.arange(40)[:,None]-np.arange(40));values,vectors=np.linalg.eigh(R)
for seed in range(12):
    x=simulate_associations(R,values,vectors,3,.005,seed,seed+100)
    assert len(set(x['causal']))==3
    np.testing.assert_allclose(x['realized_h2'],.005,rtol=1e-12)
    np.testing.assert_allclose(x['v'],np.einsum('ij,j->i',R,x['beta'])+x['noise'])
    np.testing.assert_allclose(x['Z'],np.sqrt(200000)*x['v'])
print('PASS: 100 datasets, 600 CARMA searches, 2400 method results; exact PVE and N-scaled 1% prior.')
