"""One command submits setup, the paired 20-locus add-on, and a report."""
import argparse,fcntl,getpass,json,os,shlex,subprocess,time
from pathlib import Path
from verify import verify
ROOT=Path(__file__).resolve().parent

def atomic(path,obj):
    tmp=path.with_suffix('.partial');tmp.write_text(json.dumps(obj,indent=2)+'\n');os.replace(tmp,path)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--base',type=Path,default=ROOT.parent/'rcc-carma-s21-v9')
    p.add_argument('--dry-run',action='store_true');p.add_argument('--resume',action='store_true')
    p.add_argument('--report-only',action='store_true')
    p.add_argument('--concurrency',type=int,default=20);p.add_argument('--time',default='24:00:00')
    a=p.parse_args();base=a.base.resolve();verify()
    if not (base/'setup.sh').exists():raise RuntimeError('Missing original CARMA bundle')
    if not 1<=a.concurrency<=20:raise ValueError('Concurrency must be 1–20')
    cfg=json.loads((ROOT/'config.json').read_text());e=cfg['execution']
    registry=ROOT/'submissions.json';(ROOT/'logs').mkdir(exist_ok=True)
    with (ROOT/'submission.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=json.loads(registry.read_text()) if registry.exists() else {'jobs':[]}
        if state['jobs'] and not a.dry_run:
            if not (a.resume or a.report_only):raise RuntimeError('Already submitted; use --resume after jobs finish')
            if any(r['state']=='submitting' for r in state['jobs']):raise RuntimeError('Uncertain previous submission; inspect Slurm before retrying')
            q=subprocess.run(['squeue','--noheader','--user',getpass.getuser(),'--format=%i'],capture_output=True,text=True,check=True)
            jobs=[r['job_id'] for r in state['jobs'] if r['state']=='submitted']
            if any(i==j or i.startswith(j+'_') for i in q.stdout.split() for j in jobs):
                raise RuntimeError('This add-on still has pending/running jobs')
        stages=['report'] if a.report_only else ['setup','locus','report'];previous=None
        for stage in stages:
            cmd=['sbatch','--parsable','--nodes=1','--ntasks=1','--cpus-per-task=1',
                 *( ['--account='+e['account']] if e['account'] else [] ),'--partition='+e['partition'],
                 '--mem='+('48G' if stage=='locus' else '8G'),
                 '--time='+(a.time if stage=='locus' else '02:00:00'),
                 '--chdir='+str(ROOT),'--job-name=finimom9-'+stage,
                 '--output='+str(ROOT/'logs'/f'{stage}_%A_%a.log'),
                 '--error='+str(ROOT/'logs'/f'{stage}_%A_%a.log')]
            if stage=='locus':cmd+=['--array=1-20%'+str(a.concurrency)]
            if previous:cmd+=['--dependency='+('afterany:' if stage=='report' else 'afterok:')+previous]
            cmd += [str(ROOT/'job.sh'),stage,str(base)]
            print(shlex.join(cmd),flush=True)
            if a.dry_run:previous=str(900000+len(stages));continue
            row=dict(stage=stage,state='submitting',command=cmd,utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
            state['jobs'].append(row);atomic(registry,state)
            r=subprocess.run(cmd,text=True,capture_output=True)
            row.update(stdout=r.stdout.strip(),stderr=r.stderr.strip())
            if r.returncode:
                row['state']='submission_failed';atomic(registry,state);raise RuntimeError(r.stderr)
            previous=r.stdout.strip().split(';')[0]
            if not previous.isdigit():atomic(registry,state);raise RuntimeError('Unexpected sbatch output; inspect Slurm')
            row.update(state='submitted',job_id=previous);atomic(registry,state)
            print('Submitted',stage,previous,flush=True)
if __name__=='__main__':main()
