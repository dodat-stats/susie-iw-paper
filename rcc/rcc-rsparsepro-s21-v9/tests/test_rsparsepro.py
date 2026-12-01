"""Instrumentation must preserve native outputs and count all training passes."""
import importlib.util,sys,tempfile
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import BASE,config,read
from fit import run_rsparsepro
spec=importlib.util.spec_from_file_location('native',BASE/'packages/RSparsePro_LD/rsparsepro_ld.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
p=40;N=200000;R=.8**abs(np.arange(p)[:,None]-np.arange(p));z=R[:,[5,25]]@np.array([8.,6.])+np.random.default_rng(37).standard_normal(p)
for causal_positions in [[5,25],[5,9]]:
 z=R[:,causal_positions]@np.array([12.,10.])+np.random.default_rng(37).standard_normal(p)
 for method in ['RSparsePro','RSparsePro relaxed']:
  settings=dict(config()['rsparsepro'])
  if method.endswith('relaxed'):settings['maxldthres']=1.
  eff,eg,em,pip,ztilde=module.adaptive_train(z,R,**settings)
  with tempfile.TemporaryDirectory() as tmp:
   d=Path(tmp);R.astype('<f8').tofile(d/'ld.bin')
   pd.DataFrame({'variant_index':np.arange(p),'study_variant_index':np.arange(p)*2,'v':z/np.sqrt(N),'Z':z}).to_csv(d/'truth.tsv',sep='\t',index=False)
   run_rsparsepro({'identifiers':{'task':1},'N':N,'p':p,'p_study':p*2,'ld':str(d/'ld.bin'),'truth':str(d/'truth.tsv'),'output':str(d)},method)
   out=d/method
   saved=pd.read_csv(out/'pip.tsv',sep='\t');np.testing.assert_array_equal(saved.pip,pip)
   assert read(out/'credible_sets.json')['sets']==[list(map(int,cs)) for cs in eff.values()]
   assert read(out/'credible_sets.json')['study_sets']==[[int(j)*2 for j in cs] for cs in eff.values()]
   summary=read(out/'summary.json');trace=read(out/'tuning_trace.json')
   assert summary['settings']==settings
   assert summary['total_rsparsepro_iterations']==sum(t['iterations'] for t in trace)
   assert summary['niter']==trace[-1]['iterations'] and all(0<t['iterations']<=100 for t in trace)
   assert all({'ordered','between_lead_max_abs_r','within_set_min_abs_r'}<=t.keys() for t in trace)
   assert summary['elapsed_seconds']>0 and summary['wrapper_elapsed_seconds']>=summary['elapsed_seconds']
   print('PASS:',method,'instrumentation reproduces native PIPs and sets, including full tuning path.')
