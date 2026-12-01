"""One array across both experiments: up to 32 locus jobs in total, never 64."""
import argparse
import getpass
import os
import shlex
import subprocess
from common import BASE,config,freeze,lock,read,atomic_json


def check_previous(registry):
    if not registry.exists():return
    state=read(registry)
    if any(x['state']=='submitting' for x in state['jobs']):
        raise RuntimeError('Uncertain prior submission: inspect Slurm and submissions.json before retrying')
    jobs={x['job_id'] for x in state['jobs'] if x['state']=='submitted'}
    result=subprocess.run(['squeue','--noheader','--user',getpass.getuser(),'--format=%i'],capture_output=True,text=True,check=True)
    active={j for j in jobs if any(x==j or x.startswith(j+'_') for x in result.stdout.split())}
    if active:raise RuntimeError('Add-on jobs are still active/pending; overlapping submission is disabled: '+','.join(sorted(active)))


def locus_ids(experiments,missing_only=False):
    result=[]
    for exp in experiments:
        os.environ['RCC_EXPERIMENT']=exp
        for region in range(1,31):
            if missing_only:
                from locus import finished
                if finished(region):continue
            result.append(region+(30 if exp=='divergence' else 0))
    return result


def commands(experiments,ids,concurrency,time_override=None,dependency=None):
    c=config()
    def base(stage):
        e=c['execution'][stage]
        return ['sbatch','--parsable','--nodes=1','--ntasks=1',
                *( ['--account='+c['execution']['account']] if c['execution']['account'] else [] ),'--partition='+c['execution']['partition'],
                '--cpus-per-task='+str(e['cpus']),'--mem='+e['mem'],
                '--time='+(time_override if stage=='locus' and time_override else e['time']),
                '--chdir='+str(BASE)]
    result=[]
    if ids:
        result.append(('locus',base('locus')+['--job-name=v9-ser-locus',
            '--array='+','.join(map(str,ids))+'%'+str(concurrency),
            '--output='+str(BASE/'logs/locus_%A_%a.log'),'--error='+str(BASE/'logs/locus_%A_%a.log'),
            str(BASE/'job.sbatch'),'locus']))
    for exp in experiments:
        cmd=base('report')+['--job-name=v9-ser-report',
            '--output='+str(BASE/f'logs/{exp}_report_%j.log'),'--error='+str(BASE/f'logs/{exp}_report_%j.log')]
        if dependency:cmd+=['--dependency=afterany:'+dependency]
        result.append(('report_'+exp,cmd+[str(BASE/'job.sbatch'),'report',exp]))
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--dry-run',action='store_true');p.add_argument('--missing-only',action='store_true')
    p.add_argument('--concurrency',type=int,default=32);p.add_argument('--time');p.add_argument('--report-only',action='store_true')
    p.add_argument('--experiment',choices=['both','reference_size','divergence'],default='both');a=p.parse_args()
    if not 1<=a.concurrency<=32:raise ValueError('Concurrency must be between 1 and 32')
    experiments=config()['experiments'] if a.experiment=='both' else [a.experiment]
    registry=BASE/'submissions.json'
    with lock(BASE/'submission.lock'):
        if not a.dry_run:
            from source_data import preflight
            check_previous(registry);preflight()
            for exp in experiments:os.environ['RCC_EXPERIMENT']=exp;freeze()
            (BASE/'logs').mkdir(exist_ok=True)
        ids=[] if a.report_only else locus_ids(experiments,a.missing_only)
        state=read(registry) if registry.exists() else {'jobs':[]}
        array=None
        for stage,cmd in commands(experiments,ids,a.concurrency,a.time):
            if stage.startswith('report') and array:cmd.insert(2,'--dependency=afterany:'+array)
            print(shlex.join(cmd),flush=True)
            if a.dry_run:
                if stage=='locus':array='123450'
                continue
            row={'stage':stage,'state':'submitting','command':cmd};state['jobs'].append(row);atomic_json(registry,state)
            r=subprocess.run(cmd,capture_output=True,text=True)
            row.update(stdout=r.stdout.strip(),stderr=r.stderr.strip())
            if r.returncode:
                row['state']='submission_failed';atomic_json(registry,state);raise RuntimeError(r.stderr)
            job=r.stdout.strip().split(';')[0]
            if not job.isdigit():atomic_json(registry,state);raise RuntimeError('Uncertain sbatch response; inspect queue')
            row.update(state='submitted',job_id=job);atomic_json(registry,state)
            if stage=='locus':array=job
        print('Dry run: no jobs submitted.' if a.dry_run else 'Submitted; python check_progress.py shows both experiments.')


if __name__=='__main__':main()
