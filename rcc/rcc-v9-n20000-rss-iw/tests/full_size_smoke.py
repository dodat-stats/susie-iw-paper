"""One production-sized 1-Mb study, all six LD conditions and RSS/IW."""
import os,sys,tempfile,shutil,json,subprocess,time
from pathlib import Path
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE))
from common import environment
scratch=tempfile.TemporaryDirectory(prefix='v9-fullsize-');root=Path(scratch.name);bundle=root/'bundle'
shutil.copytree(BASE,bundle,ignore=shutil.ignore_patterns('r-library','build','results','logs','.environment','.venv','.mpl-cache','__pycache__','validation','submissions.json','*.lock'))
c=json.loads((bundle/'config.json').read_text());c['run_id']='isolated_full_size_smoke'
c['simulation'].update(n_regions=1,n_loci_per_length=1,sequence_lengths=[1000000],n_draws=1,L_true=[3],h2=[.01])
(bundle/'config.json').write_text(json.dumps(c,indent=2)+'\n');(bundle/'.environment').mkdir()
shutil.copy2(BASE/'.environment/r.json',bundle/'.environment/r.json');(bundle/'.environment/python.json').write_text(json.dumps(environment(),indent=2)+'\n')
env=os.environ.copy();env.update(RCC_EXPERIMENT='reference_size',RCC_R_LIBRARY=os.environ.get('RCC_R_LIBRARY',str(BASE/'r-library')),RCC_NODE_SCRATCH=str(root/'scratch'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MPLCONFIGDIR=str(root/'mpl'))
print('Full-size smoke workdir:',root,flush=True);start=time.monotonic()
try:
 with (root/'run.log').open('w') as stream:r=subprocess.run([sys.executable,'locus.py','--region','1'],cwd=bundle,env=env,stdout=stream,stderr=subprocess.STDOUT)
 if r.returncode:print((root/'run.log').read_text()[-14000:]);raise RuntimeError('Full-size pipeline failed')
 work=bundle/'results/isolated_full_size_smoke_reference_size';meta=json.loads((work/'regions/region_001/metadata.json').read_text())
 idx=json.loads((work/'archives/task_0001.json').read_text());fits=[v['metadata'] for k,v in idx['records'].items() if k.startswith('fits/')]
 assert meta['N']==20000 and meta['N0']==5000
 assert len(fits)==12 and all(x['status'] in ('converged','nonconverged') for x in fits)
 assert not list(work.rglob('*.bin')) and not list(work.rglob('*.trees')) and not list(work.rglob('spectrum.npz'))
 result={'N':meta['N'],'N0':meta['N0'],'sequence_length':meta['sequence_length'],'p':meta['p'],'n_study_common_candidates':meta['n_study_common_candidates'],'fixed_counts':meta['fixed_counts'],'n_fits':12,'elapsed_seconds':time.monotonic()-start,'ld_seconds':meta['elapsed_seconds'],'ld_files_retained':0,'fits':fits}
 (BASE/'validation/full_size_smoke.json').write_text(json.dumps(result,indent=2)+'\n')
 print('PASS: production-sized locus;',meta['p'],'SNPs; 12 method fits; seconds',result['elapsed_seconds'],flush=True)
 scratch.cleanup()
except BaseException:scratch._finalizer.detach();raise
