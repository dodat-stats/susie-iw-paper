import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='2'
import json, logging, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from native_fit import fit_native
from ld_core import file_sha, atomic_json
job=json.loads(Path(sys.argv[1]).read_text());panel=job['panel'];out=Path(job['output'])
tab=pd.read_csv(job['input'],sep='\t',float_precision='round_trip');n=panel['p_retained']
if file_sha(job['ld'])!=panel['ld_sha256']:raise ValueError('LD changed')
R=np.fromfile(job['ld'],dtype='<f8').reshape(n,n)
z=np.sqrt(panel['n_gwas'])*tab.v.to_numpy(float)
if not np.allclose(z,tab.z,rtol=1e-14,atol=1e-12):raise ValueError('Incorrect z scale')
if not np.isfinite(R).all() or not np.allclose(R,R.T,atol=1e-10) or not np.allclose(np.diag(R),1,atol=1e-8):raise ValueError('Invalid LD')
logging.basicConfig(filename=out/'algorithm.log',filemode='w',level=logging.INFO,force=True)
start=time.monotonic();summary=dict(locus=panel['locus'],replication=panel['replication'],n_reference=panel['n_reference'],
    panel='in_sample' if panel['replication']==0 else 'reference',method='RSparsePro',N=panel['n_gwas'],
    p_full=panel['p_full'],p_retained=n,signature=job['signature'],score_convention='sqrt(N)*v')
files=['summary.json']
try:
    result=fit_native(z,R,json.loads(Path('simulation_config.json').read_text())['rsparsepro'])
    summary.update(status='converged' if result['converged'] else 'nonconverged',n_cs=len(result['eff']),
        niter=result['trace'][-1]['iterations'],total_iterations=sum(t['iterations'] for t in result['trace']),
        fallback=result['single_effect_fallback'],vare=result['final_vare'],eta0=None,lambda_=None,error='',warnings='')
    pd.DataFrame(dict(variant_id=tab.variant_id,study_variant_index=tab.study_variant_index,
        PIP=result['pip_unrounded'],PIP_rounded=result['pip'])).to_csv(out/'pip.tsv.gz',sep='\t',index=False,compression='gzip')
    rows=[dict(CS='L'+str(int(k)+1),variant_id=tab.variant_id.iloc[j],study_variant_index=int(tab.study_variant_index.iloc[j]),PIP=float(result['pip_unrounded'][j]))
        for k,members in result['eff'].items() for j in members]
    pd.DataFrame(rows,columns=['CS','variant_id','study_variant_index','PIP']).to_csv(out/'cs_members.tsv',sep='\t',index=False)
    np.savez_compressed(out/'posterior.npz',variant_ids=tab.variant_id.to_numpy(str),study_variant_indices=tab.study_variant_index,
        gamma=result['gamma'],beta_mu=result['beta_mu'],ztilde=result['ztilde_unrounded'])
    atomic_json(out/'tuning_trace.json',result['trace'])
    files+=['pip.tsv.gz','cs_members.tsv','posterior.npz','tuning_trace.json']
except Exception as ex:summary.update(status='error',error=str(ex),warnings='',n_cs=None)
summary['elapsed_seconds']=time.monotonic()-start
atomic_json(out/'summary.json',summary)
atomic_json(out/'complete.json',dict(fingerprint=job['fingerprint'],signature=job['signature'],method='RSparsePro',status=summary['status'],
    files={f:file_sha(out/f) for f in files}))
print(summary,flush=True)
