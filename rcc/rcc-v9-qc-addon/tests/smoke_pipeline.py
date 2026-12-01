"""Isolated, small end-to-end fixture; never modifies production input/results.

Requires --original-bundle locally. Generates actual msprime LD twice in both
experiments, restores archived truth, runs the native QC/RSS workers, checks
checkpoint/reports/resume and proves source files remain unchanged. Baseline
metrics are structural test fixtures, not scientific performance results.
"""
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile,zipfile
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--original-bundle',type=Path,required=True);args=p.parse_args()
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(code,cwd,env):
    r=subprocess.run([sys.executable,'-c',code],cwd=cwd,env=env,text=True,capture_output=True)
    if r.returncode:print(r.stdout);print(r.stderr);raise RuntimeError('Fixture failed')
    print(r.stdout[-1500:],flush=True)

with tempfile.TemporaryDirectory(prefix='v9-qc-smoke-') as tmp:
    root=Path(tmp);parent=root/'original';addon=root/'addon'
    ignore=shutil.ignore_patterns('results','logs','.venv','r-library','.environment','__pycache__','validation','submissions.json','*.lock','source_location.json')
    shutil.copytree(args.original_bundle,parent,ignore=ignore)
    shutil.copytree(BASE,addon,ignore=ignore)
    orig=json.loads((parent/'config.json').read_text());orig['run_id']='TEST_ONLY_v9_fixture'
    s=orig['simulation'];s.update(n_regions=1,n_draws=1,n_loci_per_length=1,sequence_lengths=[100000],
        n_gwas=400,n_reference=100,n_individuals=500,reference_sizes=[100,50],divergence_times=[1,100],L_true=[1],h2=[.01])
    orig['reporting']['bootstrap_replicates']=20;write(parent/'config.json',orig)
    new=json.loads((addon/'config.json').read_text());new.update(source_run_id=orig['run_id'],simulation=s,fitting=orig['fitting'])
    new['reporting']['bootstrap_replicates']=20;write(addon/'config.json',new)
    write(addon/'source_location.json',{'bundle':str(parent)})
    (parent/'.environment').mkdir();write(parent/'.environment/r.json',{'TEST_ONLY':True})
    # Scientific runtime checks are covered separately; this fixture verifies its
    # installed RSS version without requiring a local copy of the old IW package.
    (parent/'r_environment.R').write_text('check_r_environment <- function() stopifnot(as.character(packageVersion("susieR"))=="0.16.6")\n')
    env=os.environ.copy();env.update(RCC_SOURCE_BUNDLE=str(parent),PYTHONDONTWRITEBYTECODE='1',
        OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR=str(root/'mpl'),RCC_NODE_SCRATCH=str(root/'node'))
    for key in ['RCC_RESULTS_ROOT','RCC_REGION_SCRATCH','RCC_TASK_SCRATCH','RCC_ARCHIVE_TASK','RCC_ARCHIVE_LEASE']:
        env.pop(key,None)
    for exp in ['reference_size','divergence']:
        env['RCC_EXPERIMENT']=exp
        run('''
import os,json,shutil
from pathlib import Path
from common import *
atomic_json(BASE/'.environment/python.json',environment())
from generate import generate_region
from fit import simulate_task
from locus import retain_summaries
from storage import TaskArchive,node_scratch
freeze()
with node_scratch(1) as scratch:
 ld=scratch/'ld';os.environ.update(RCC_REGION_ID='1',RCC_REGION_SCRATCH=str(ld))
 generate_region(1);out=region_summary_dir(1);out.mkdir(parents=True,exist_ok=True);retain_summaries(ld,out)
 os.environ['RCC_ARCHIVE_TASK']='1';os.environ['RCC_TASK_SCRATCH']=str(scratch/'task')
 truth=simulate_task(1);a=TaskArchive(1)
 with a.writer():a.put('truth',truth,{'status':'complete'})
 index=read(a.index_path);index['complete']=True;atomic_json(a.index_path,index)
 # These zero-set baseline records exercise the reporting join, not inference.
 import pandas as pd
 rows=[{**task_spec(1),'h2':.01,'panel':panel,'method':method,'status':'converged','scored':True,
        'n_cs':0,'covered_cs':0,'covered_causal':0,'elapsed_seconds':0.,'niter':0,'n_causal_available':1}
       for panel in panels() for method in config()['methods']]
 report=work()/'report';report.mkdir();pd.DataFrame(rows).to_csv(report/'fit_metrics.csv',index=False)
 atomic_json(report/'run_metadata.json',{'configuration':config(),'specification':read(work()/'specification.json')})
print('Original fixture generated and archived:',config()['experiment'])
''',parent,env)
        source=parent/'results'/(orig['run_id']+'_'+exp)
        shutil.copy2(source/'specification.json',addon/'provenance'/f'v9_{exp}_specification.json')
    before={str(p):digest(p) for p in parent.rglob('*') if p.is_file()}
    for exp in ['reference_size','divergence']:
        env['RCC_EXPERIMENT']=exp
        run('''
import json,sys,subprocess
from common import *
from locus import run_locus
from storage import TaskArchive
run_locus(1)
a=TaskArchive(1);assert a.finished();a.audit()
# Emulate interruption immediately before the final method's indexed checkpoint.
# The uncommitted bytes stay on disk, just as in an interrupted append.
last=list(a.index['records'])[-1];saved=dict(a.index['records']);tail=a.index['records'].pop(last)
a.index['committed_bytes']=tail['offset'];a.index['complete']=False
atomic_json(a.index_path,a.index);(region_summary_dir(1)/'fits_complete.json').unlink()
run_locus(1)
a=TaskArchive(1);assert a.finished();a.audit()
for key,record in saved.items():
 if key!=last:assert a.index['records'][key]==record
before={str(p):sha(p) for p in work().rglob('*') if p.is_file()}
run_locus(1)
assert before=={str(p):sha(p) for p in work().rglob('*') if p.is_file()}
subprocess.run([sys.executable,'report.py','--no-plots'],check=True)
done=read(work()/'report/completion.json');assert done['complete'] and done['all_fits_valid'],done
assert done['saved']==6 and done['combined_matched_datasets']==1,done
assert not list(work().rglob('*.bin')) and not list(work().rglob('*.npz'))
assert read(region_summary_dir(1)/'source_LD_verified.json')['exact_match']
print('PASS: regenerated exact LD, native workers, both QC methods, in-sample+references, source truth, checkpoint audit, partial method resume, idempotent finished resume, merged report; '+config()['experiment'])
''',addon,env)
    assert before=={str(p):digest(p) for p in parent.rglob('*') if p.is_file()}
    subprocess.run([sys.executable,'export_results.py'],cwd=addon,env=env,check=True,capture_output=True)
    with zipfile.ZipFile(addon/'v9_qc_addon_results.zip') as z:
        assert 'reference_size/report/dataset_identity.csv' in z.namelist()
        assert 'divergence/report/combined_fit_metrics.csv' in z.namelist()
        assert not any(n.endswith(('.bin','.npz','.rds','.pack')) for n in z.namelist())
    print('PASS: combined two-experiment report export contains no LD/posteriors.')
    print('PASS: source fixture files unchanged; no production results created.')
