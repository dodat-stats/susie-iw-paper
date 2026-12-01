"""Optional 80-fit validation in an isolated temporary bundle; does not change production settings."""
import sys,os,shutil,json,subprocess,time,tempfile
from pathlib import Path
b=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(b));from common import environment
root=Path(tempfile.mkdtemp(prefix='s21-end-to-end-'));bundle=root/'bundle';print('Validation directory:',root,flush=True)
if bundle.exists():raise SystemExit('Existing smoke directory; preserve it and choose a new path')
shutil.copytree(b,bundle,ignore=shutil.ignore_patterns('r-library','build','results','logs','.environment','.venv','.mpl-cache','__pycache__','validation','submissions.json','*.lock'))
c=json.loads((bundle/'config.json').read_text());c['run_id']='isolated_end_to_end'
c['simulation'].update(n_regions=2,n_loci_per_length=2,sequence_lengths=[50000],n_gwas=200000,n_reference=5000,n_individuals=205000,reference_sizes=[5000,2500,1000,500,250],n_draws=1,mutation_rate=2.36e-8,individual_block_size=2000)
c['reporting']['bootstrap_replicates']=100
(bundle/'config.json').write_text(json.dumps(c,indent=2)+'\n');(bundle/'.environment').mkdir()
shutil.copy2(b/'.environment/r.json',bundle/'.environment/r.json');(bundle/'.environment/python.json').write_text(json.dumps(environment(),indent=2)+'\n')
env=os.environ.copy();env.update(RCC_EXPERIMENT='reference_size',RCC_R_LIBRARY=os.environ.get('RCC_R_LIBRARY',str(b/'r-library')),RCC_NODE_SCRATCH=str(root/'scratch'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MPLCONFIGDIR=str(root/'mpl'))
started=time.monotonic()
def run(args):
 print('Running',args,flush=True)
 with (root/'run.log').open('a') as log:r=subprocess.run([sys.executable,*args],cwd=bundle,env=env,stdout=log,stderr=subprocess.STDOUT)
 if r.returncode:print((root/'run.log').read_text()[-14000:]);raise RuntimeError(args)
for region in [1,2]:run(['locus.py','--region',str(region)])
run(['-c','from common import task_map; from storage import TaskArchive; print("Audited records:",sum(TaskArchive(t["task"]).audit() for t in task_map()))']);run(['report.py']);run(['check_progress.py']);run(['runtime_summary.py']);run(['export_results.py'])
run(['locus.py','--region','1'])
w=bundle/'results/isolated_end_to_end_reference_size'
done=json.loads((w/'report/completion.json').read_text());assert done['expected']==80 and done['all_fits_valid'] and done['complete']
assert not list(w.rglob('*.bin')) and not list(w.rglob('spectrum.npz'))
assert not any((root/'scratch').iterdir())
for name in ['RSparsePro-oracle-boxplots','RSparsePro-reference-mismatch']:
 for ext in ['png','pdf']:assert (w/'report'/f'{name}.{ext}').stat().st_size>10000
result={'configuration_changes':{'n_regions':2,'sequence_length':50000,'N':200000,'reference_sizes':[5000,2500,1000,500,250],'n_draws':1,'bootstrap_replicates':100,'mutation_rate':2.36e-8},'completion':done,'elapsed_seconds':time.monotonic()-started,'both_figures_generated':True,'export_succeeded':True,'completed_locus_skipped_on_resume':True,'LD_retained':False}
if os.environ.get('RCC_VALIDATION_DIR'):
 target=Path(os.environ['RCC_VALIDATION_DIR']);target.mkdir(parents=True,exist_ok=True)
 (target/'end_to_end.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',result,flush=True)
