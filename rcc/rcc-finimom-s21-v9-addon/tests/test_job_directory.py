"""Run a spool copy with Slurm's working directory, plus direct local invocation."""
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
source=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix='finimom-job-directory-') as temp:
    root=Path(temp);bundle=root/'bundle';spool=root/'spool';fake=root/'bin'
    for d in [bundle,spool,fake]:d.mkdir()
    shutil.copyfile(source/'job.sh',bundle/'job.sh')
    shutil.copyfile(source/'job.sh',spool/'slurm_script')
    (bundle/'activate.sh').write_text('export FINIMOM_BASE="$1"\n')
    (bundle/'verify.py').touch();(bundle/'summarize.py').touch();(bundle/'run_locus.py').touch()
    logger='#!'+sys.executable+'\nimport os,json,sys\nfrom pathlib import Path\np=Path(os.environ["FAKE_LOG"])\nr=json.loads(p.read_text()) if p.exists() else []\nr.append(dict(cwd=os.getcwd(),args=sys.argv[1:]));p.write_text(json.dumps(r))\n'
    (fake/'python').write_text(logger);(fake/'python').chmod(0o755)
    env=dict(os.environ,PATH=str(fake)+os.pathsep+os.environ['PATH'],FAKE_LOG=str(root/'calls.json'),
             SLURM_JOB_ID='12345',SLURM_ARRAY_TASK_ID='7')
    # --chdir sets cwd independently of the spool path and submission location.
    env['SLURM_SUBMIT_DIR']=str(root)
    for stage in ['setup','locus','report']:
        (fake/'Rscript').write_text(logger);(fake/'Rscript').chmod(0o755)
        r=subprocess.run(['bash',str(spool/'slurm_script'),stage,str(root/'base')],cwd=bundle,env=env,capture_output=True,text=True)
        assert r.returncode==0,r.stderr
    env.pop('SLURM_JOB_ID')
    r=subprocess.run(['bash',str(bundle/'job.sh'),'report',str(root/'base')],cwd=root,env=env,capture_output=True,text=True)
    assert r.returncode==0,r.stderr
    calls=json.loads((root/'calls.json').read_text())
    assert all(Path(x['cwd']).resolve()==bundle.resolve() for x in calls)
    assert any(x['args']==['-u','run_locus.py','--base',str(root/'base'),'--region','7'] for x in calls)
print('Spool-copy setup/locus/report and direct-invocation directory checks passed')
