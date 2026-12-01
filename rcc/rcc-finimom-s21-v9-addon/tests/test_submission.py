"""Exercise submission ordering/duplicate guards using fake Slurm, never real jobs."""
import hashlib,json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
source=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix='finimom-submit-test-') as temp:
    root=Path(temp);bundle=root/'addon';bundle.mkdir();base=root/'base';base.mkdir()
    (base/'setup.sh').touch()
    for name in ['submit.py','verify.py','config.json','job.sh']:shutil.copyfile(source/name,bundle/name)
    (bundle/'bundle_manifest.json').write_text(json.dumps({'files':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in bundle.iterdir()}}))
    fake=root/'bin';fake.mkdir()
    sbatch=fake/'sbatch'
    sbatch.write_text('#!'+sys.executable+'\nimport os,json,sys\nfrom pathlib import Path\np=Path(os.environ["FAKE_LOG"])\nr=json.loads(p.read_text()) if p.exists() else []\nr.append(sys.argv[1:]);p.write_text(json.dumps(r));print(10000+len(r))\n')
    squeue=fake/'squeue';squeue.write_text('#!'+sys.executable+'\nimport os\nprint(os.environ.get("FAKE_ACTIVE",""))\n')
    for p in [sbatch,squeue]:p.chmod(0o755)
    env=dict(os.environ,PATH=str(fake)+os.pathsep+os.environ['PATH'],FAKE_LOG=str(root/'calls.json'))
    def run(*args):return subprocess.run([sys.executable,str(bundle/'submit.py'),'--base',str(base),*args],env=env,capture_output=True,text=True)
    assert run('--dry-run').returncode==0 and not (root/'calls.json').exists()
    r=run();assert r.returncode==0,r.stderr
    calls=json.loads((root/'calls.json').read_text());assert len(calls)==3
    assert '--array=1-20%20' in calls[1] and '--dependency=afterok:10001' in calls[1]
    assert '--dependency=afterany:10002' in calls[2]
    assert run().returncode!=0
    env['FAKE_ACTIVE']='10002_3';assert run('--resume').returncode!=0
    assert len(json.loads((root/'calls.json').read_text()))==3
    env['FAKE_ACTIVE']='';assert run('--resume').returncode==0
    assert len(json.loads((root/'calls.json').read_text()))==6
print('Submission ordering, duplicate/active-job guards and resume checks passed')
