#!/usr/bin/env python3
"""Isolate a conflicting RSparsePro specification; reuse completed HLA RSS/IW."""
import argparse
import copy
from contextlib import ExitStack
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import signal
import sys
import uuid

HERE = Path(__file__).resolve().parent
RECEIPT = 'rsparsepro_recovery.json'

def read(path): return json.loads(Path(path).read_text())
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path, obj):
    path=Path(path);tmp=path.with_name(path.name+'.partial')
    tmp.write_text(json.dumps(obj,indent=2)+'\n');tmp.replace(path)

def lock(stack,path):
    handle=stack.enter_context(Path(path).open('a'))
    try:fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:raise RuntimeError('Another process is using this run; stop it before recovery.')

def prepare(root):
    rp=root/'rsparsepro';receipt=root/RECEIPT
    for phase in ['screen','insample','pilot']:
        if read(root/phase/'batch_state.json').get('status')!='complete':
            raise ValueError('Expected completed '+phase+' phase; refusing to change its configuration.')
    for cfg in ['pilot/config.json','insample/config.json']:
        if not (root/cfg).is_file():raise ValueError('Missing completed source: '+cfg)
    if receipt.exists():
        plan=read(receipt)
    else:
        if any((rp/'results').rglob('complete.json')) or any((rp/'results').rglob('summary.json')):
            raise ValueError('RSparsePro already has fit results. Preserve them; this recovery is for a pre-fit conflict only.')
        old=read(rp/'config.json');e=read(rp/'experiment.json')
        if e!=old['experiment'] or e['loci']!=['HLA_LDL'] or e['many_replications']!=10:
            raise ValueError('Unexpected HLA RSparsePro configuration.')
        source=old['sources']['many']
        if Path(source['directory']).resolve()!=(root/'pilot').resolve() or sha(root/'pilot/config.json')!=source['config_sha256']:
            raise ValueError('Completed RSS/IW source configuration differs.')
        token=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:8]
        backup=rp/'recovery_backups'/token;backup.mkdir(parents=True)
        # Preserve every configuration/state artifact before changing anything.
        names=['config.json','experiment.json','batch_state.json','batch_status.tsv','run_root.txt',
               'preflight_complete.json','preparation_issues.json','source_pairing_audit.tsv','source_fit_summary.tsv']
        for name in names:
            if (rp/name).exists():shutil.copy2(rp/name,backup/name)
        newe=copy.deepcopy(e);newe['run_suffix']='_rsparsepro_hla64_recovery_'+token
        newc=copy.deepcopy(old);newc['experiment']=newe
        newc['output_config']['run_id']=source['config']['output_config']['run_id']+newe['run_suffix']
        ebytes=(json.dumps(newe,indent=2)+'\n').encode()
        newc['code']['experiment.json']=hashlib.sha256(ebytes).hexdigest()
        plan=dict(backup=str(backup.relative_to(root)),old_output_run_id=old['output_config']['run_id'],
                  new_output_run_id=newc['output_config']['run_id'],old_config_sha256=sha(rp/'config.json'),
                  old_experiment_sha256=sha(rp/'experiment.json'),new_config=newc,new_experiment=newe,
                  completed_source_hashes={f:sha(root/f) for f in ['pilot/config.json','insample/config.json']},
                  status='planned')
        write(receipt,plan)
    for name,digest in plan['completed_source_hashes'].items():
        if sha(root/name)!=digest:raise ValueError('Completed source changed: '+name)
    for name,key,oldsha in [('experiment.json','new_experiment','old_experiment_sha256'),
                            ('config.json','new_config','old_config_sha256')]:
        path=rp/name
        if sha(path)!=plan[oldsha] and read(path)!=plan[key]:
            raise ValueError('Unexpected change during recovery: '+name)
    if plan['status']=='planned':
        # Repeating after interruption is safe: planned new values are fixed.
        write(rp/'experiment.json',plan['new_experiment'])
        write(rp/'config.json',plan['new_config'])
        for name in ['batch_state.json','batch_status.tsv','run_root.txt','preflight_complete.json',
                     'preparation_issues.json','source_pairing_audit.tsv','source_fit_summary.tsv']:
            (rp/name).unlink(missing_ok=True)  # already copied into recovery_backups
        plan['status']='prepared';write(receipt,plan)
    print('RSparsePro recovery ready. New output run: '+plan['new_output_run_id'],flush=True)
    print('Previous settings preserved in '+plan['backup'],flush=True)
    print('Completed RSS/IW inputs, fits and adjusted LD remain unchanged.',flush=True)
    return plan

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','run']);a=p.parse_args()
    root=HERE
    if not (root/'run_overnight.py').exists():raise SystemExit('Place this script inside ~/ldl_hla64.')
    with ExitStack() as stack:
        lock(stack,root/'.overnight.lock')
        if a.command=='prepare':
            lock(stack,root/'rsparsepro/.batch.lock')
            prepare(root);return 0
        plan=read(root/RECEIPT)
        if plan['status']!='prepared':raise ValueError('Run prepare first.')
        for name,key in [('config.json','new_config'),('experiment.json','new_experiment')]:
            if read(root/'rsparsepro'/name)!=plan[key]:raise ValueError('Recovery settings changed: '+name)
        for name,digest in plan['completed_source_hashes'].items():
            if sha(root/name)!=digest:raise ValueError('Completed source changed: '+name)
        # Import the existing supervisor without modifying its source or upstream settings.
        sys.path.insert(0,str(root))
        import run_overnight as runner
        signal.signal(signal.SIGTERM,runner.w.interrupted)
        runner.PHASES=[('rsparsepro','run_batch.py')]
        runner.w.STOP.unlink(missing_ok=True)
        (root/'rsparsepro/STOP_AFTER_STEP').unlink(missing_ok=True)
        return runner.run()  # RSparsePro, then final exports and normal overall status.

if __name__=='__main__':sys.exit(main())
