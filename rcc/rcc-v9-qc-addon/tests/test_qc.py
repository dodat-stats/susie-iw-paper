import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.stats import chi2
from qc_slalom import analyze

N=200000;p=60;R=.9**np.abs(np.arange(p)[:,None]-np.arange(p));v=np.zeros(p);v[0]=20/np.sqrt(N)
rows,d=analyze(v,R,N);lead=d['lead_variant_index'];assert lead==0
with np.errstate(divide='ignore',invalid='ignore'):
    expected=(np.sqrt(N)*v-R[:,lead]*20)**2/(1-R[:,lead]**2)
np.testing.assert_allclose(rows[1:,4],expected[1:])
expected_removed=(R[:,lead]**2>.6)&(-chi2.logsf(expected,1)/np.log(10)>4)
np.testing.assert_array_equal(rows[:,6].astype(bool),expected_removed)
assert d['slalom_eligible'] and d['slalom_suspicious'] and d['n_outliers']>0
assert not d['whole_locus_rejection_applied']
# Weak associations: ineligible does not mean non-suspicious; keep a null flag.
_,weak=analyze(np.zeros(p),R,N)
assert not weak['slalom_eligible'] and weak['slalom_suspicious'] is None
# Exact LD with identical scores gives an undefined nonlead diagnostic, recorded explicitly.
R2=np.eye(3);R2[0,1]=R2[1,0]=1
_,exact=analyze(np.array([10.,10.,0.])/np.sqrt(N),R2,N)
assert exact['n_nonlead_undefined_tests']==1
# Filtering is unchanged by the flag eligibility threshold.
rows2,d2=analyze(v,R,N,eligibility=1.)
np.testing.assert_array_equal(rows2[:,6],rows[:,6]);assert d2['slalom_suspicious'] is None
print('PASS: independent DENTIST-S formula, strict thresholds, separate locus flags, ineligible/undefined diagnostics, filtering independent of flag eligibility.')
