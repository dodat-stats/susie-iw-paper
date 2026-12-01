"""Submit sequential experiment arrays with a bundle-wide 32-job cap."""
import argparse,getpass,os,shlex,subprocess,time
from common import BASE,config,freeze,work,lock,atomic_json,read

def array_spec(ids):
    return ','.join(str(i) for i in ids)

def parse_ids(value,maximum):
    if value is None:return list(range(1,maximum+1))
    ids=set()
    for term in value.split(','):
        if '-' in term:
            a,b=map(int,term.split('-'));ids.update(range(a,b+1))
        else:ids.add(int(term))
    if not ids or min(ids)<1 or max(ids)>maximum:raise ValueError('Invalid region IDs')
    return sorted(ids)

def check_previous(registry):
    if not registry.exists():return
    r=read(registry)
    if any(x['state']=='submitting' for x in r['jobs']):raise RuntimeError('Uncertain prior submission; inspect Slurm and submissions.json before retrying.')
    jobs={x['job_id'] for x in r['jobs'] if x['state']=='submitted'}
    q=subprocess.run(['squeue','--noheader','--user',getpass.getuser(),'--format=%i'],capture_output=True,text=True,check=True)
    active={job for job in jobs if any(x==job or x.startswith(job+'_') for x in q.stdout.split())}
    if active:raise RuntimeError('This bundle still has active/pending jobs; overlapping submission is disabled: '+','.join(sorted(active)))

def main():
    p=argparse.ArgumentParser();p.add_argument('--dry-run',action='store_true');p.add_argument('--missing-only',action='store_true')
    p.add_argument('--experiment',choices=['both','reference_size','divergence'],default='both');p.add_argument('--ids')
    p.add_argument('--time');p.add_argument('--mem');p.add_argument('--concurrency',type=int,default=config()['execution']['locus']['concurrency'])
    p.add_argument('--account');p.add_argument('--partition');p.add_argument('--report-only',action='store_true');a=p.parse_args()
    if not 1<=a.concurrency<=32:raise ValueError('Concurrency must be 1–32')
    registry=BASE/'submissions.json';experiments=['reference_size','divergence'] if a.experiment=='both' else [a.experiment]
    if not a.dry_run:
        (BASE/'logs').mkdir(exist_ok=True)
    with lock(BASE/'submission.lock'):
        if not a.dry_run:check_previous(registry)
        state=read(registry) if registry.exists() else {'jobs':[]};dependency=None
        for exp in experiments:
            os.environ['RCC_EXPERIMENT']=exp;c=config()
            if not a.dry_run:freeze()
            ids=parse_ids(a.ids,c['simulation']['n_regions'])
            if a.missing_only:
                from locus import finished
                ids=[i for i in ids if not finished(i)]
            stages=(['locus'] if ids and not a.report_only else [])+['report']
            for stage in stages:
                e=c['execution'][stage]
                account = a.account or c['execution']['account']
                account_args = ['--account='+account] if account else []
                cmd=['sbatch','--parsable','--nodes=1','--ntasks=1',*account_args,f"--partition={a.partition or c['execution']['partition']}",f"--cpus-per-task={e['cpus']}",f"--mem={a.mem or e['mem']}",f"--time={a.time or e['time']}",f'--chdir={BASE}',f'--job-name=v9-{exp[:3]}-{stage}',f'--output={BASE}/logs/{exp}_{stage}_%A_%a.log',f'--error={BASE}/logs/{exp}_{stage}_%A_%a.log']
                if stage=='locus':cmd+=['--array='+array_spec(ids)+f'%{min(a.concurrency,len(ids))}']
                if dependency:cmd+=['--dependency=afterany:'+dependency]
                cmd += [str(BASE/'job.sbatch'),exp,stage];print(shlex.join(cmd),flush=True)
                if a.dry_run:dependency=str(123450+len(state['jobs']));state['jobs'].append({'state':'dry_run'});continue
                row={'experiment':exp,'stage':stage,'command':cmd,'ids':ids if stage=='locus' else [],'state':'submitting','utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
                state['jobs'].append(row);atomic_json(registry,state)
                result=subprocess.run(cmd,capture_output=True,text=True)
                row.update(stdout=result.stdout.strip(),stderr=result.stderr.strip())
                if result.returncode:
                    row['state']='submission_failed';atomic_json(registry,state);raise RuntimeError(result.stderr)
                dependency=result.stdout.strip().split(';')[0]
                if not dependency.isdigit():atomic_json(registry,state);raise RuntimeError('Unexpected sbatch output; inspect submission outcome.')
                row.update(state='submitted',job_id=dependency);atomic_json(registry,state)
                print('Submitted:',dependency,flush=True)
    print('Dry run: no jobs submitted.' if a.dry_run else 'Submitted. Use python check_progress.py to inspect compact indexes.')
if __name__=='__main__':main()
