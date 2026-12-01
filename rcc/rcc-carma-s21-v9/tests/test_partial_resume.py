"""Resume an interrupted locus: reconstruct panel maps/LD, preserve saved fits."""
import os,sys,tempfile,shutil,json,subprocess,time,hashlib,io,zipfile
from pathlib import Path
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE))
from common import environment
scratch=tempfile.TemporaryDirectory(prefix='carma9-resume-');root=Path(scratch.name);bundle=root/'bundle'
shutil.copytree(BASE,bundle,ignore=shutil.ignore_patterns('r-library','build','results','logs','.environment','.venv','.mpl-cache','__pycache__','validation','submissions.json','*.lock'))
c=json.loads((bundle/'config.json').read_text());c['run_id']='isolated_partial_resume'
c['designs']=[{'design':'unrestricted','L_true':3}]
c['simulation'].update(n_regions=1,n_loci_per_length=1,sequence_lengths=[50000],n_gwas=200000,n_reference=5000,n_individuals=205000,reference_sizes=[5000,2500,1000,500,250],n_draws=1,L_true=[3],h2=[.005],mutation_rate=2.36e-8,individual_block_size=2000)
c['reporting']['bootstrap_replicates']=100
c['carma']['tau']=3.84146/(c['simulation']['n_gwas']*.01)
(bundle/'config.json').write_text(json.dumps(c,indent=2)+'\n');(bundle/'.environment').mkdir()
shutil.copy2(BASE/'.environment/r.json',bundle/'.environment/r.json');(bundle/'.environment/python.json').write_text(json.dumps(environment(),indent=2)+'\n')
env=os.environ.copy();env.update(RCC_EXPERIMENT='reference_size',RCC_R_LIBRARY=os.environ.get('RCC_R_LIBRARY',str(BASE/'r-library')),RCC_NODE_SCRATCH=str(root/'scratch'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
print('Partial-resume test:',root,flush=True);started=time.monotonic()
def run():
 with (root/'run.log').open('a') as log:r=subprocess.run([sys.executable,'locus.py','--region','1'],cwd=bundle,env=env,stdout=log,stderr=subprocess.STDOUT)
 if r.returncode:print((root/'run.log').read_text()[-12000:]);raise RuntimeError('Locus execution failed')
def payload(path,record,name):
 with path.open('rb') as f:f.seek(record['offset']);raw=f.read(record['length'])
 with zipfile.ZipFile(io.BytesIO(raw)) as z:return z.read(name)
try:
 run();work=bundle/'results/isolated_partial_resume_reference_size'
 idx=work/'archives/task_0001.json';pack=idx.with_suffix('.pack')
 before=json.loads(idx.read_text());records=before['records'];assert len(records)==25
 region=work/'regions/region_001';fingerprint=(region/'ld_fingerprint.json').read_bytes()
 # Model a crash after appending the final fit bytes but before committing its
 # index: leave the bytes as an uncommitted tail. Only this temp test is edited.
 key=list(records)[-1];record=records.pop(key);expected_pip=payload(pack,record,'pip.tsv')
 before['committed_bytes']=record['offset'];before['complete']=False
 idx.write_text(json.dumps(before));(region/'fits_complete.json').unlink()
 run();after=json.loads(idx.read_text())
 assert after['complete'] and len(after['records'])==25
 for k,r in records.items():assert after['records'][k]==r
 assert payload(pack,after['records'][key],'pip.tsv')==expected_pip
 assert (region/'ld_fingerprint.json').read_bytes()==fingerprint
 assert not list(work.rglob('*.bin')) and not list(work.rglob('spectrum.npz'))
 assert not any((root/'scratch').iterdir())
 # Confirm the downstream resume did not redo its saved CARMA parent, then
 # exercise LD-free reporting, figures, full archive audit, and ZIP export.
 assert key.endswith('/CARMA_SuSiE')
 assert all(after['records'][k]==r for k,r in records.items() if k.endswith('/CARMA'))
 for command in [['report.py'],['export_results.py'],['check_progress.py'],['runtime_summary.py'],
                 ['-c','from storage import TaskArchive; print(TaskArchive(1).audit())']]:
  with (root/'run.log').open('a') as log:r=subprocess.run([sys.executable,*command],cwd=bundle,env=env,stdout=log,stderr=subprocess.STDOUT)
  if r.returncode:print((root/'run.log').read_text()[-12000:]);raise RuntimeError(command)
 done=json.loads((work/'report/completion.json').read_text())
 assert done['expected']==24 and done['all_fits_valid'] and done['complete']
 for ext in ['png','pdf']:assert (work/'report'/f'CARMA-reference-mismatch.{ext}').stat().st_size>10000
 result={'saved_fits_preserved':23,'missing_fit_refit':1,'carma_not_rerun_on_downstream_resume':True,'panel_maps_and_LD_fingerprints_identical':True,'resumed_PIPs_identical':True,'LD_retained':0,'all_24_fits_valid':True,'figures_and_export_verified':True,'elapsed_seconds':time.monotonic()-started}
 if os.environ.get('RCC_VALIDATION_DIR'):
  target=Path(os.environ['RCC_VALIDATION_DIR']);target.mkdir(parents=True,exist_ok=True)
  (target/'partial_resume.json').write_text(json.dumps(result,indent=2)+'\n')
  shutil.copy2(work/'report/CARMA-reference-mismatch.png',target/'smoke_preview.png')
  shutil.copy2(root/'run.log',target/'end_to_end.log')
 print('PASS:',result,flush=True);scratch.cleanup()
except BaseException:scratch._finalizer.detach();raise
