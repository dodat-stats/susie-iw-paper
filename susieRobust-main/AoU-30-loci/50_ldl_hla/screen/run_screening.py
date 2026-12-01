#!/usr/bin/env python3
import json,os,signal,sys
from pathlib import Path
import worker_runner as w
HERE=Path(__file__).resolve().parent
w.HERE=HERE;w.STATE=HERE/'batch_state.json';w.STOP=HERE/'STOP_AFTER_STEP'
def run():
    os.chdir(HERE);c=json.loads((HERE/'config.json').read_text());s=w.read_settings()
    state=json.loads(w.STATE.read_text()) if w.STATE.exists() else dict(run_id=c['run_id'],loci={})
    if state['run_id']!=c['run_id']:raise ValueError('Wrong saved run')
    state.update(status='running',pid=os.getpid())
    try:
        w.recover_orphaned_workers(state);w.disk_check(s);w.save_state(state)
        if w.active_applications():raise w.InfrastructureError('Another YARN analysis is active')
        for step in ['freeze','cohort-check']:
            if not w.run_step(state,'_batch',step,[sys.executable,'screen_loci.py',step],s,'preflight'):raise w.InfrastructureError('Frozen inputs failed verification')
        for locus in c['loci']:
            for phase in ['gwas','reference','ld']:
                w.disk_check(s)
                if not w.run_step(state,locus['id'],phase,[sys.executable,'screen_loci.py',phase,'--locus',locus['id']],s,phase,hail=phase in ['gwas','reference']):break
        bad=any(r['status']!='success' for x in state['loci'].values() for r in x.values())
        state['status']='finished_with_issues' if bad else 'complete';w.save_state(state);return int(bad)
    except (KeyboardInterrupt,InterruptedError):state['status']='stopped';w.save_state(state);return 130
    except Exception as ex:state.update(status='needs_attention',detail=str(ex));w.save_state(state);return 1
if __name__=='__main__':
    signal.signal(signal.SIGTERM,w.interrupted);sys.exit(run())
