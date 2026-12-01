"""Run both complete pipelines on small, isolated coalescent simulations.

Production config/data are never modified. Output is a compact validation JSON.
"""
import os,sys,tempfile,shutil,json,subprocess,time,hashlib
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common import environment
scratch=tempfile.TemporaryDirectory(prefix='v9-smoke-');root=Path(scratch.name);bundle=root/'bundle'
shutil.copytree(BASE,bundle,ignore=shutil.ignore_patterns('r-library','build','results','logs','.environment','.venv','.mpl-cache','__pycache__','validation','submissions.json','*.lock'))
c=json.loads((bundle/'config.json').read_text());c['run_id']='isolated_pipeline_smoke'
c['simulation'].update(n_regions=1,n_loci_per_length=1,sequence_lengths=[10000],n_gwas=1000,n_reference=100,n_individuals=1100,reference_sizes=[100,80,60,40,20],n_draws=2,L_true=[3],mutation_rate=5e-7,individual_block_size=200)
(bundle/'config.json').write_text(json.dumps(c,indent=2)+'\n')
(bundle/'.environment').mkdir();shutil.copy2(BASE/'.environment/r.json',bundle/'.environment/r.json')
(bundle/'.environment/python.json').write_text(json.dumps(environment(),indent=2)+'\n')
env=os.environ.copy();env.update(RCC_R_LIBRARY=os.environ.get('RCC_R_LIBRARY',str(BASE/'r-library')),RCC_NODE_SCRATCH=str(root/'scratch'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MPLCONFIGDIR=str(root/'mpl'))
log=root/'smoke.log';print('Smoke workdir:',root,flush=True);results=[]
def run(args):
 with log.open('a') as stream:r=subprocess.run(args,cwd=bundle,env=env,stdout=stream,stderr=subprocess.STDOUT)
 if r.returncode:
  print(log.read_text()[-18000:]);raise RuntimeError(f'Smoke command failed: {args}; logs retained at {root}')
try:
 for exp,n in [('reference_size',216),('divergence',216)]:
  env['RCC_EXPERIMENT']=exp;started=time.monotonic();run([sys.executable,'locus.py','--region','1'])
  work=bundle/'results'/f'isolated_pipeline_smoke_{exp}'
  indexes=list((work/'archives').glob('*.json'));assert len(indexes)==2
  summaries=[r['metadata'] for f in indexes for k,r in json.loads(f.read_text())['records'].items() if k.startswith('fits/')]
  assert len(summaries)==n and all(r['status'] in ('converged','nonconverged') for r in summaries)
  assert all(r['max_iter']==(200 if r['method'] in ('IW','IW100') else 100) for r in summaries)
  assert all(r['niter']<=r['max_iter'] for r in summaries if r['niter'] is not None)
  assert all(r['total_rsparsepro_iterations']>=r['niter'] for r in summaries if r['method']=='RSparsePro')
  forbidden=list(work.rglob('*.bin'))+list(work.rglob('*.trees'))+list(work.rglob('spectrum.npz'));assert not forbidden
  before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (work/'archives').glob('*.pack')}
  run([sys.executable,'locus.py','--region','1'])
  after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (work/'archives').glob('*.pack')};assert before==after
  # Interrupted-locus marker recovery does not regenerate LD or refit.
  (work/'regions/region_001/fits_complete.json').unlink();run([sys.executable,'locus.py','--region','1'])
  assert before=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (work/'archives').glob('*.pack')}
  run([sys.executable,'report.py']);done=json.loads((work/'report/completion.json').read_text());assert done['complete'] and done['saved']==n
  assert (work/'report/performance_all_L.pdf').exists() and (work/'report/credible_set_size_histograms.pdf').exists()
  import pandas as pd
  metrics=pd.read_csv(work/'report/fit_metrics.csv')
  assert metrics.n_causal_total.eq(3).all()
  assert (metrics.covered_causal<=metrics.n_causal_available).all()
  assert (metrics.cs_power<=metrics.causal_availability_ceiling+1e-12).all()
  assert (metrics[metrics.method.eq('RSS')].lambda_used==0).all()
  assert (metrics[metrics.method.eq('RSS_weak')].lambda_used==.001).all()
  assert (metrics[metrics.method.eq('RSS_shrinkage')].lambda_used==metrics[metrics.method.eq('RSS_shrinkage')].lambda_hat).all()
  assert not any((root/'scratch').iterdir())
  # Audit full archives once; confirms compact posterior payload integrity.
  for task in [1,2]:run([sys.executable,'storage.py','inspect','--task',str(task),'--verify'])
  meta=json.loads((work/'regions/region_001/metadata.json').read_text())
  results.append(dict(experiment=exp,n_fits=n,p=meta['p'],statuses=done['by_status'],panel_variant_counts=meta['panel_variant_counts'],elapsed_seconds=time.monotonic()-started,ld_files_retained=0,resume_unchanged=True,report_complete=True))
  print('PASS',results[-1],flush=True)
 (BASE/'validation').mkdir(exist_ok=True)
 (BASE/'validation/smoke_pipeline.json').write_text(json.dumps(results,indent=2)+'\n')
 run([sys.executable,'export_results.py'])
 assert (bundle/'v9_results.zip').exists()
 # Retain small preview figures only, never LD or genotype files.
 previews=BASE/'validation/preview';previews.mkdir(exist_ok=True)
 for exp in ['reference_size','divergence']:
  source=bundle/'results'/f'isolated_pipeline_smoke_{exp}'/'report'
  shutil.copy2(source/'performance_all_L.png',previews/f'{exp}.png')
 scratch.cleanup();print('PASS: both coalescent designs, all six methods, per-method archives, report generation, resume, LD cleanup.')
except BaseException:
 scratch._finalizer.detach();raise
