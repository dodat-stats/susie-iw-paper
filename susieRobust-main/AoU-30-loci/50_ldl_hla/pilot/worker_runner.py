#!/usr/bin/env python3
"""Isolated workers, bounded retries, and cleanup for the in-sample LD supervisor."""
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
import uuid

HERE=Path(__file__).resolve().parent
STATE=HERE/'batch_state.json'
STOP=HERE/'STOP_AFTER_STEP'


class InfrastructureError(RuntimeError):pass


def now():return datetime.now(timezone.utc).isoformat(timespec='seconds')


def say(message):print(now(),message,flush=True)


def atomic_json(path,value):
    tmp=path.with_suffix(path.suffix+'.partial')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)


def save_state(state):
    state['updated_at']=now();atomic_json(STATE,state)
    path=HERE/'batch_status.tsv';tmp=path.with_suffix('.partial')
    with tmp.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['locus','step','status','attempts','elapsed_seconds','log','detail'])
        for locus,steps in state['loci'].items():
            for step,record in steps.items():
                w.writerow([locus,step,record.get('status'),record.get('attempts'),
                    record.get('elapsed_seconds'),record.get('log'),record.get('detail','')])
    tmp.replace(path)


def command_output(args):
    try:r=subprocess.run(args,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=45)
    except (OSError,subprocess.TimeoutExpired) as e:raise InfrastructureError('YARN check failed: '+str(e)) from e
    if r.returncode:raise InfrastructureError('YARN check failed: '+r.stderr[-2000:])
    return r.stdout


def active_applications():
    out=command_output(['yarn','application','-list','-appStates','SUBMITTED,ACCEPTED,RUNNING'])
    if 'Total number of applications' not in out:
        raise InfrastructureError('Cannot interpret YARN application listing; refusing to overlap jobs')
    apps=[]
    for line in out.splitlines():
        fields=line.split()
        if len(fields)>1 and re.fullmatch(r'application_\d+_\d+',fields[0]):
            apps.append((fields[0],fields[1]))
    return apps


def owned_applications(name):return [app for app,n in active_applications() if n==name]


def cleanup_yarn(name):
    # Exact unique application name, never all applications belonging to a user.
    for app in owned_applications(name):
        say('Stopping owned YARN application '+app)
        command_output(['yarn','application','-kill',app])
    for _ in range(6):
        if not owned_applications(name):return
        time.sleep(5)
    raise InfrastructureError('Owned YARN application did not stop; batch paused to prevent overlap: '+name)


def stop_process(process):
    if process.poll() is None:
        try:os.killpg(process.pid,signal.SIGTERM)
        except ProcessLookupError:pass
        try:process.wait(timeout=15)
        except subprocess.TimeoutExpired:pass
    # The JVM can outlive Python. The process group is dedicated to this worker.
    try:os.killpg(process.pid,signal.SIGKILL)
    except ProcessLookupError:pass
    process.wait()


def execute(args,log,timeout,heartbeat,app_name=None,on_start=None):
    env=os.environ.copy()
    env.update(PYTHONUNBUFFERED='1',AOU_PYTHON=sys.executable,AOU_BATCH_WORKER_TOKEN=log.stem,
               OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',VECLIB_MAXIMUM_THREADS='4')
    receipt_path=log.with_suffix('.receipt.json')
    env['AOU_STEP_RECEIPT']=str(receipt_path)
    if app_name:
        env['AOU_HAIL_APP_NAME']=app_name
        env['AOU_HAIL_LOG']=str(log.with_suffix('.hail.log'))
    start=time.monotonic();next_heartbeat=start+heartbeat;process=None;code=None;committed_at=None
    log.parent.mkdir(parents=True,exist_ok=True)
    try:
        with log.open('w') as stream:
            process=subprocess.Popen(args,cwd=HERE,env=env,stdout=stream,stderr=subprocess.STDOUT,start_new_session=True)
            if on_start is not None:on_start(process.pid,log.stem)
            while process.poll() is None:
                elapsed=time.monotonic()-start
                if receipt_path.exists():
                    receipt=json.loads(receipt_path.read_text())
                    if receipt.get('token')!=log.stem or receipt.get('status')!='complete':
                        raise InfrastructureError('Invalid worker completion receipt')
                    if committed_at is None:committed_at=time.monotonic()
                    if app_name and time.monotonic()-committed_at>=30:
                        say('Verified output committed; ending owned worker stalled during Hail shutdown')
                        code=0;break
                if elapsed>=timeout and (committed_at is None or not app_name):
                    say('TIMEOUT: '+log.name);code=124;break
                if time.monotonic()>=next_heartbeat:
                    say(f'Running {log.name}: {elapsed/60:.1f} min; details in logs/')
                    next_heartbeat=time.monotonic()+heartbeat
                time.sleep(.5)
            if code is None:code=process.returncode
    finally:
        if process is not None:stop_process(process)
        if app_name:
            cleanup_yarn(app_name)
            unexpected=active_applications()
            if unexpected:raise InfrastructureError('Unexpected active YARN application; refusing to overlap jobs: '+str(unexpected))
    return code,round(time.monotonic()-start,1)


def known_input_failure(log):
    # Retry transport/startup failures; do not repeat known scientific/QC exclusions.
    text=log.read_text(errors='replace')[-12000:]
    return any(x in text for x in ('Frozen output differs','checksum mismatch',
        'Checkpoint identity differs','Reused GWAS mismatch','PLINK participants differ',
        'PLINK variants differ','BIM allele mismatch','Outside 16-GB memory bounds',
        'exceeds 4-GiB estimate','Frozen variants/associations are misaligned'))


def run_step(state,locus,step,args,settings,timeout_kind=None,hail=False):
    steps=state['loci'].setdefault(locus,{})
    attempt_history=steps.get(step,{}).get('history',[])
    for attempt in range(1,settings['max_attempts']+1):
        if (STOP.exists() or (HERE.parent/'STOP_AFTER_STEP').exists()):raise InterruptedError('Stop requested at a step boundary')
        token=uuid.uuid4().hex[:12]
        name='ldl-refrep30-'+locus+'-'+step+'-'+token if hail else None
        log=HERE/'logs'/locus/(step+'-'+token+'.log')
        record=dict(status='running',attempts=len(attempt_history)+1,log=str(log.relative_to(HERE)),
                    started_at=now(),history=attempt_history,owned_app_name=name)
        steps[step]=record;save_state(state)
        say(locus+' / '+step+f' START (attempt {attempt})')
        def started(pid,token):
            record.update(worker_group=pid,worker_token=token);save_state(state)
        code,elapsed=execute(args,log,settings['timeouts_seconds'][timeout_kind or step],
                             settings['heartbeat_seconds'],name,on_start=started)
        record.update(status='success' if code==0 else 'failed',elapsed_seconds=elapsed,returncode=code)
        if code!=0:record['detail']=log.read_text(errors='replace')[-2000:]
        record['history']=attempt_history+[dict(returncode=code,elapsed_seconds=elapsed,log=record['log'],ended_at=now())]
        attempt_history=record['history'];save_state(state)
        say(locus+' / '+step+' '+record['status'].upper()+f' ({elapsed:.1f} s)')
        if code==0:return True
        if known_input_failure(log) or attempt==settings['max_attempts']:return False
        # Interruptible wait, honoring a graceful stop request.
        for _ in range(settings['retry_delay_seconds']):
            if (STOP.exists() or (HERE.parent/'STOP_AFTER_STEP').exists()):raise InterruptedError('Stop requested before retry')
            time.sleep(1)
    return False


def read_settings():
    s=json.loads((HERE/'runner_config.json').read_text())
    if not 1<=s['max_attempts']<=3:raise ValueError('Use 1-3 bounded attempts')
    if not 1<=s['heartbeat_seconds']<=60:raise ValueError('Heartbeat must be 1-60 seconds')
    if not 0<=s['retry_delay_seconds']<=300:raise ValueError('Retry delay outside bounds')
    if not all(10<=s['timeouts_seconds'][k]<=86400 for k in ('panel','fit','finish','report','preflight')):
        raise ValueError('Step deadlines must be 10-86400 seconds')
    if s['minimum_free_disk_gib']<1:raise ValueError('Keep at least 1 GiB free-space guard')
    return s


def disk_check(settings):
    import importlib.util
    spec=importlib.util.spec_from_file_location('hla_resources', HERE.parent/'resource_guard.py' if HERE.name in ('screen','insample','pilot','rsparsepro') else HERE/'resource_guard.py')
    guard=importlib.util.module_from_spec(spec);spec.loader.exec_module(guard)
    guard.check_resources(HERE)
    free=shutil.disk_usage(HERE).free/1024**3
    if free<settings['minimum_free_disk_gib']:
        raise InfrastructureError(f'Only {free:.1f} GiB free; free space before resuming')


def recover_orphaned_workers(state):
    # A previous supervisor could have been killed before recording final state.
    for steps in state.get('loci',{}).values():
        for rec in steps.values():
            if rec.get('status')=='running':
                terminate_recorded_group(rec)
                if rec.get('owned_app_name'):cleanup_yarn(rec['owned_app_name'])
                rec.update(status='interrupted',detail='Recovered an interrupted supervisor run')


def terminate_recorded_group(rec):
    group=rec.get('worker_group');token=rec.get('worker_token')
    if not group or not token:return
    if not Path('/proc').is_dir():raise InfrastructureError('Orphan recovery requires Linux /proc')
    def matches():
        for path in Path('/proc').iterdir():
            if not path.name.isdigit():continue
            try:
                if os.getpgid(int(path.name))!=group:continue
                if ('AOU_BATCH_WORKER_TOKEN='+token).encode() in (path/'environ').read_bytes().split(b'\0'):
                    return True
            except (OSError,ProcessLookupError):continue
        return False
    if not matches():return
    say('Stopping interrupted worker process group '+str(group))
    os.killpg(group,signal.SIGTERM)
    for _ in range(15):
        if not matches():return
        time.sleep(1)
    if matches():os.killpg(group,signal.SIGKILL)



def interrupted(signum,frame):raise KeyboardInterrupt
