#!/usr/bin/env python3
"""Sequential, resumable 64-GB runner for Sections 2.3 and 2.4."""
import argparse
import fcntl
import json
import os
import shutil
import signal
import sys
import common as q
import worker_runner as w
from initialize import initialize

def settings(c):
    e=c['experiment']
    return dict(max_attempts=e['retries'],heartbeat_seconds=e['heartbeat_seconds'],retry_delay_seconds=20,
        minimum_free_disk_gib=e['min_free_gib'],timeouts_seconds=dict(preflight=7200,fit=e['worker_timeout_seconds'],report=7200))

def run(c,only=None):
    s=settings(c);jobs=q.schedule(c)
    if only:jobs=[j for j in jobs if j[0]==only]
    state=json.loads(w.STATE.read_text()) if w.STATE.exists() else dict(run_id=c['output_config']['run_id'],loci={})
    state.update(status='running',pid=os.getpid(),started_at=w.now())
    try:
        w.recover_orphaned_workers(state);w.save_state(state);w.disk_check(s)
        if shutil.which('yarn') and w.active_applications():
            raise w.InfrastructureError('Another YARN analysis is active. Finish/stop it, then resume this bundle.')
        if not w.run_step(state,'_batch','preflight',[sys.executable,'initialize.py','--preflight'],s,'preflight'):
            raise w.InfrastructureError('Source pairing audit failed. See the preflight log; no new fits were started.')
        ready=json.loads((q.HERE/'preflight_complete.json').read_text())['ready_loci']
        for i,(locus,rep,n) in enumerate(jobs,1):
            if locus not in ready:
                state['loci'].setdefault(locus,{})[q.case_key(locus,rep,n)]=dict(status='not_prepared')
                w.save_state(state);continue
            w.disk_check(s)
            step=q.case_key(locus,rep,n).split('/',1)[1].replace('/','_')
            ok=w.run_step(state,locus,step,[sys.executable,'fit_case.py',locus,str(rep),str(n)],s,'fit')
            if ok:
                summary=json.loads((q.HERE/'results'/q.case_key(locus,rep,n)/'summary.json').read_text())
                if summary['status']!='converged':state['loci'][locus][step]['status']=summary['status'];w.save_state(state)
            else:
                # Failed cases remain explicit and resumable, but never accumulate
                # one dense matrix per failure on the small app's disk.
                from fit_case import cleanup
                cleanup(q.case_key(locus,rep,n))
            # A failed fit is recorded; remaining independent fits continue.
            w.say(f'Cases attempted: {i}/{len(jobs)}')
            # Section 2.3 export is available before the extra APOE replications start.
            if (i==len(jobs) or (i<len(jobs) and jobs[i][2]==-1)):
                w.run_step(state,'_batch','report',[sys.executable,'summarize.py'],s,'report')
        w.run_step(state,'_batch','final_report',[sys.executable,'summarize.py'],s,'report')
        completion=json.loads((q.HERE/'reports/completion.json').read_text()) if (q.HERE/'reports/completion.json').exists() else {}
        state['status']='complete' if completion.get('complete') else 'finished_with_issues'
        w.save_state(state);w.say('Finished: '+state['status']+'; see reports/completion.json')
        return int(state['status']!='complete')
    except (KeyboardInterrupt,InterruptedError):
        state['status']='stopped';w.save_state(state);w.say('Stopped; same launch command resumes.');return 130
    except Exception as error:
        state.update(status='needs_attention',detail=str(error));w.save_state(state);w.say(str(error));return 1

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['init','run','status','stop','report'],nargs='?',default='run')
    p.add_argument('--many-source');p.add_argument('--apoe-source');p.add_argument('--locus')
    a=p.parse_args();os.chdir(q.HERE)
    if a.command=='status':
        if not w.STATE.exists():print('Not started');return 0
        s=json.loads(w.STATE.read_text());print('Status:',s['status'],'Updated:',s.get('updated_at'))
        counts={}
        for locus,steps in s['loci'].items():
            if locus=='_batch':continue
            for name,r in steps.items():
                counts[r['status']]=counts.get(r['status'],0)+1
                if r['status']=='running':print('Running:',locus,name,'Log:',r['log'])
        print('Case statuses:',counts,'/ 31 planned cases (30 reference + 1 baseline)')
        if s.get('detail'):print(s['detail'])
        return 0
    if a.command=='stop':w.STOP.touch();print('Will stop after current worker');return 0
    with (q.HERE/'.batch.lock').open('w') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:print('Already running; use status.');return 0
        c=initialize(a.many_source,a.apoe_source)
        if a.command=='init':print('Ready:',c['output_config']['run_id']);return 0
        if a.command=='report':
            from summarize import summarize
            summarize(c);return 0
        if a.locus and a.locus not in c['experiment']['loci']:raise ValueError('Unknown locus')
        w.STOP.unlink(missing_ok=True);return run(c,a.locus)

if __name__=='__main__':
    signal.signal(signal.SIGTERM,w.interrupted)
    sys.exit(main())
