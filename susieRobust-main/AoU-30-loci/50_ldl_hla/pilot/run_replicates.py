#!/usr/bin/env python3
"""One sequential, resumable supervisor for five nested draws across 18 loci."""
import argparse
import copy
import fcntl
import json
import os
from pathlib import Path
import shutil
import signal
import sys
import worker_runner as w

HERE=Path(__file__).resolve().parent
w.STATE=HERE/'batch_state.json'


def initialize(source):
    path=HERE/'config.json';e=json.loads((HERE/'experiment.json').read_text())
    if path.exists():
        c=json.loads(path.read_text())
        if c['experiment']!=e:raise ValueError('Experiment changed; use a distinct directory/run ID')
        if source and str(Path(source).expanduser().resolve())!=c['source_directory']:
            raise ValueError('Existing config points to another source directory')
        return c
    if source:directory=Path(source).expanduser().resolve()
    else:
        candidates=[]
        for d in HERE.parent.iterdir():
            if d==HERE or not (d/'config.json').is_file():continue
            try:
                candidate=json.loads((d/'config.json').read_text())
                if candidate.get('output_config',{}).get('run_id','').endswith('_hla64_insample_tol1e4_v1'):
                    candidates.append(d)
            except (ValueError,TypeError):continue
        if len(candidates)!=1:raise ValueError('Initialize through the root start_overnight.sh launcher')
        directory=candidates[0].resolve()
    old=json.loads((directory/'config.json').read_text())
    source_config=old['output_config'];cohort_config=old['cohort_config']
    if not set(e['loci'])<=set(x['id'] for x in source_config['loci']) or not source_config['run_id'].endswith('_hla64_insample_tol1e4_v1'):
        raise ValueError('Expected the 18-locus adjusted in-sample bundle')
    if e['replications']!=10 or e['reference_sizes']!=[5000,1500,500] or e['reference_ld']!='raw':
        raise ValueError('This version freezes 10 replications of raw nested 5000/1500/500 reference LD')
    if e['call_rate_min']!=source_config['call_rate_min']:raise ValueError('Reference QC differs from original screening')
    output=copy.deepcopy(source_config);output['run_id']=source_config['run_id']+e['output_run_suffix']
    c=dict(baseline_fit_run_id='ldl_hla64_insample_tol1e4_v1',source_directory=str(directory),source_output_config=source_config,
           cohort_config=cohort_config,output_config=output,experiment=e)
    w.atomic_json(path,c);return c


def report(state,settings):
    if w.run_step(state,'_batch','report',['Rscript','summarize.R'],settings,'report'):
        return w.run_step(state,'_batch','upload_report',[sys.executable,'replicate_worker.py','publish-reports'],settings,'report')
    return False


def run(c,loci=None,reps=None):
    settings=w.read_settings();e=c['experiment']
    loci=loci or e['loci'];reps=sorted(set(reps or range(1,e['replications']+1)))
    if not set(loci)<=set(e['loci']) or any(r<1 or r>e['replications'] for r in reps):raise ValueError('Unknown locus/replication')
    state=json.loads(w.STATE.read_text()) if w.STATE.exists() else dict(run_id=c['output_config']['run_id'],loci={})
    if state['run_id']!=c['output_config']['run_id']:raise ValueError('Wrong saved run')
    state.update(status='running',pid=os.getpid(),started_at=w.now())
    try:
        w.recover_orphaned_workers(state);w.save_state(state);w.disk_check(settings)
        if not shutil.which('Rscript'):raise w.InfrastructureError('Rscript is not available')
        if shutil.which('yarn') and w.active_applications():
            raise w.InfrastructureError('Another YARN analysis is active; finish or stop it before running these fits')
        for label,args in [('R_packages',['Rscript','check_environment.R']),
                           ('frozen_data',[sys.executable,'replicate_worker.py','preflight'])]:
            if not w.run_step(state,'_batch',label,args,settings,'preflight'):
                raise w.InfrastructureError('Preflight failed; see batch_status.tsv and its log')
        total=len(loci)*len(reps)*len(e['reference_sizes']);finished=0
        available=json.loads((HERE/'preflight.json').read_text()).get('ready_loci',[])
        for locus in loci:
            if locus not in available:
                for rep in reps:
                    for n in e['reference_sizes']:
                        for method in ('RSS','IW'):
                            state['loci'].setdefault(locus,{})[f'rep{rep:03d}_n{n}_{method}']=dict(status='not_prepared',detail='See preparation_issues.json')
                w.save_state(state)
                continue
            for rep in reps:
                for n in e['reference_sizes']:
                    w.disk_check(settings);prefix=f'rep{rep:03d}_n{n}'
                    common=['--locus',locus,'--rep',str(rep),'--n',str(n)]
                    ready=w.run_step(state,locus,prefix+'_LD',[sys.executable,'replicate_worker.py','panel',*common],settings,'panel')
                    if ready:
                        for method in ('RSS','IW'):
                            step=prefix+'_'+method
                            ok=w.run_step(state,locus,step,['Rscript','fit_one.R',locus,str(rep),str(n),method],settings,'fit')
                            path=HERE/'results'/locus/f'rep{rep:03d}'/f'n{n}'/method/'summary.json'
                            if ok:
                                status=json.loads(path.read_text())['status']
                                if status!='converged':state['loci'][locus][step]['status']=status;w.save_state(state)
                        # Both methods have been attempted before the generated LD is discarded.
                        if not w.run_step(state,locus,prefix+'_finish',[sys.executable,'replicate_worker.py','finish',*common],settings,'finish'):
                            raise w.InfrastructureError('Could not verify saved outputs/finish panel; resume to retry safely')
                    else:
                        for method in ('RSS','IW'):
                            state['loci'][locus][prefix+'_'+method]=dict(status='not_run',detail='LD preparation incomplete')
                        w.save_state(state)
                    finished+=1;w.say(f'Panels attempted this invocation: {finished}/{total} (two methods per panel)')
                if rep%5==0 or rep==reps[-1]:report(state,settings)
        report(state,settings)
        bad=any(rec.get('status')!='success' for steps in state['loci'].values() for rec in steps.values())
        subset=set(loci)!=set(e['loci']) or reps!=list(range(1,e['replications']+1))
        state['status']='finished_with_issues' if bad else ('selected_subset_complete' if subset else 'complete')
        w.save_state(state)
        w.say('Finished: '+state['status']+'. Inspect reports/fit_summary.tsv and reports/stability_overview.pdf')
        return int(bad)
    except (KeyboardInterrupt,InterruptedError):
        state['status']='stopped';w.save_state(state);w.say('Stopped; the same launch command resumes');return 130
    except Exception as error:
        state.update(status='needs_attention',detail=str(error));w.save_state(state);w.say(str(error));return 1


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['init','run','status','stop'],nargs='?',default='run')
    ap.add_argument('--source-insample');ap.add_argument('--locus',action='append');ap.add_argument('--replicate',type=int,action='append')
    a=ap.parse_args();os.chdir(HERE)
    if a.command=='status':
        if not w.STATE.exists():print('Not started');return 0
        s=json.loads(w.STATE.read_text());print('Status:',s['status'],'Updated:',s.get('updated_at'))
        counts={}
        for steps in s['loci'].values():
            for key,r in steps.items():
                if key.endswith(('_RSS','_IW')):counts[r['status']]=counts.get(r['status'],0)+1
                if r['status']=='running':print('Running:',key,'Log:',r['log'])
        print('Fit statuses:',counts);print('Detailed table: batch_status.tsv');return 0
    if a.command=='stop':w.STOP.touch();print('Will stop after current worker');return 0
    with (HERE/'.replicates.lock').open('w') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise SystemExit('This bundle is already running')
        c=initialize(a.source_insample)
        if a.command=='init':print('Ready:',c['output_config']['run_id']);return 0
        w.STOP.unlink(missing_ok=True);return run(c,a.locus,a.replicate)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,w.interrupted);sys.exit(main())
