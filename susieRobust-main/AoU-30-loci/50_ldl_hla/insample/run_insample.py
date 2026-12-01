#!/usr/bin/env python3
"""All adjusted LD first, then all baseline fits, in isolated sequential workers."""
import argparse
import copy
import fcntl
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import worker_runner as w

HERE=Path(__file__).resolve().parent
LOCI=tuple(x['id'] for x in json.loads((HERE.parent/'loci.json').read_text()))
FIT_RUN='ldl_hla64_insample_tol1e4_v1'
w.STATE=HERE/'batch_state.json'


def initialize(source=None,reuse=None):
    path=HERE/'config.json'
    if path.exists():
        c=json.loads(path.read_text())
        for value,key in [(source,'source_batch_directory'),(reuse,'source_insample_directory')]:
            if value and str(Path(value).expanduser().resolve())!=c[key]:
                raise ValueError('Saved configuration points to another source: '+key)
        if [x['id'] for x in c['output_config']['loci']]!=list(LOCI):
            raise ValueError('Locus plan changed; use a distinct run directory')
        return c
    if not source or not reuse:
        raise ValueError('Initialize through the root start_overnight.sh launcher')
    directory=Path(source).expanduser().resolve();previous=Path(reuse).expanduser().resolve()
    batch=json.loads((directory/'config.json').read_text())
    cohort=json.loads((directory/'source_config.json').read_text())
    old=json.loads((previous/'config.json').read_text())
    if not set(LOCI)<=set(x['id'] for x in batch['loci']):
        raise ValueError('Expected all 18 completed screening loci')
    if batch.get('reference_sizes')!=[500,5000] or cohort.get('reference_sizes')!=[500,2000,5000]:
        raise ValueError('Unexpected screening/cohort configuration')
    if old['batch_config']!=batch or old['cohort_config']!=cohort:
        raise ValueError('Previous in-sample run used a different screening/cohort configuration')
    if not old['output_config']['run_id'].endswith('_insample3_v1'):
        raise ValueError('Expected the original completed three-locus in-sample run')
    for key in ('genotype_uri','aux_root','seed','traits','ldl_statin_policy','bucket_uri','resource_id',
                'sample_size_convention','half_window_bp','maf_min','call_rate_min'):
        if batch[key]!=cohort[key]:raise ValueError('Source configuration mismatch: '+key)
    expected=json.loads((HERE.parent/'loci.json').read_text())
    if any(next(x for x in batch['loci'] if x['id']==l['id'])!=l for l in expected):
        raise ValueError('Screening locus coordinates/definitions differ from the frozen plan')
    output=copy.deepcopy(batch)
    output.update(run_id=batch['run_id']+'_hla64_insample_tol1e4_v1',loci=expected)
    c=dict(source_batch_directory=str(directory),source_insample_directory=str(previous),
           batch_config=batch,cohort_config=cohort,output_config=output,
           reuse_output_config=old['output_config'],sample_chunk_size=8192,cloud_checkpoint_every=4)
    w.atomic_json(path,c)
    return c


def run(c):
    settings=w.read_settings()
    if not isinstance(c['sample_chunk_size'],int) or not 4<=c['sample_chunk_size']<=8192 or c['sample_chunk_size']%4:
        raise ValueError('Invalid sample chunk size')
    state=json.loads(w.STATE.read_text()) if w.STATE.exists() else dict(run_id=c['output_config']['run_id'],loci={})
    if state['run_id']!=c['output_config']['run_id']:raise ValueError('Saved state belongs to another run')
    state.update(status='running',pid=os.getpid(),started_at=w.now())
    try:
        w.recover_orphaned_workers(state);w.save_state(state)
        for program in ('Rscript','yarn'):
            if not shutil.which(program):raise w.InfrastructureError(program+' is not available')
        w.disk_check(settings)
        if w.active_applications():raise w.InfrastructureError('Another YARN job is active; stop it before launching')
        for label,args,hail in (
            ('R_packages',['Rscript','check_environment.R'],False),
            ('inputs',[sys.executable,'insample_worker.py','preflight'],False),
            ('Hail_check',[sys.executable,'insample_worker.py','smoke'],True)):
            if not w.run_step(state,'_batch',label,args,settings,'preflight',hail=hail):
                raise w.InfrastructureError('Preflight failed; see batch_status.tsv')
        ready=[]
        # Complete every locus's adjusted LD before any in-sample/pilot fitting.
        for locus in LOCI:
            w.disk_check(settings)
            ok=True
            for phase in ('export','ld'):
                if not w.run_step(state,locus,phase,[sys.executable,'insample_worker.py',phase,'--locus',locus],
                                  settings,phase,hail=phase=='export'):
                    ok=False;break
            if ok:ready.append(locus)
            else:
                for method in ('RSS','IW'):
                    state['loci'][locus]['in_sample_adjusted_'+method]=dict(status='not_prepared',detail='LD preparation failed')
                w.save_state(state)
        w.say(f'Adjusted LD stage finished: {len(ready)}/{len(LOCI)} loci ready; fitting baselines next')
        for locus in ready:
            for method in ('RSS','IW'):
                w.disk_check(settings);step='in_sample_adjusted_'+method
                ok=w.run_step(state,locus,step,['Rscript','run_models.R',method,'in_sample_adjusted',locus],settings,'fit')
                marker=HERE/'fits'/FIT_RUN/locus/(step+'.status.json')
                if ok:
                    status=json.loads(marker.read_text())['status']
                    if status!='converged':state['loci'][locus][step]['status']=status;w.save_state(state)
        w.run_step(state,'_batch','report',['Rscript','report.R'],settings,'report')
        bad=any(rec.get('status')!='success' for steps in state['loci'].values() for rec in steps.values())
        state['status']='finished_with_issues' if bad else 'complete';w.save_state(state)
        # State publication failure is reported; prepared data are already committed individually.
        for name in ('batch_state.json','batch_status.tsv'):
            subprocess.run([sys.executable,'insample_worker.py','push','--path',str(HERE/name),
                            '--rel',f'fits/{FIT_RUN}/'+name],cwd=HERE,check=True,timeout=180)
        w.say('In-sample stage '+state['status'])
        return int(bad)
    except (KeyboardInterrupt,InterruptedError):
        state['status']='stopped';w.save_state(state);return 130
    except Exception as error:
        state.update(status='needs_attention',detail=str(error));w.save_state(state);w.say(str(error));return 2


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['init','run'],nargs='?',default='run')
    ap.add_argument('--source-batch');ap.add_argument('--source-insample')
    a=ap.parse_args();os.chdir(HERE)
    with (HERE/'.insample.lock').open('w') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise SystemExit('The in-sample stage is already running')
        c=initialize(a.source_batch,a.source_insample)
        if a.command=='init':print('Configured:',c['output_config']['run_id']);return 0
        w.STOP.unlink(missing_ok=True)
        return run(c)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,w.interrupted);sys.exit(main())
