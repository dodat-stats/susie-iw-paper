#!/usr/bin/env python3
"""HLA extension: immutable inputs, sequential workers, restartable checkpoints."""
import argparse, copy, fcntl, hashlib, json, os, signal, subprocess, sys, uuid
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'insample'))
import worker_runner as w
w.HERE=HERE; w.STATE=HERE/'overnight_state.json'; w.STOP=HERE/'STOP_AFTER_STEP'
PHASES=[('screen','run_screening.py'),('insample','run_insample.py'),('pilot','run_replicates.py'),('rsparsepro','run_batch.py')]
def read(path):return json.loads(Path(path).read_text())
def frozen(path,value):
    path=Path(path)
    if path.exists() and read(path)!=value:raise ValueError('Existing configuration differs: '+str(path))
    if not path.exists():w.atomic_json(path,value)
def discover(explicit=None):
    if explicit:candidates=[Path(explicit).expanduser().resolve()]
    else:
        candidates=[]
        for folder in HERE.parent.iterdir():
            if not (folder/'config.json').is_file():continue
            try:
                if read(folder/'config.json').get('experiment',{}).get('fit_run_id')=='ldl_refrep10_tol1e4_v1':candidates.append(folder.resolve())
            except (ValueError,OSError):pass
    if len(candidates)!=1:raise ValueError('Specify --source-many ../ldl_many_loci10 (the completed ten-replication directory)')
    old=read(candidates[0]/'config.json');e=old['experiment']
    if e['fit_run_id']!='ldl_refrep10_tol1e4_v1' or e['replications']!=10 or len(e['loci'])!=18:
        raise ValueError('Expected the completed 18-locus, ten-replication configuration')
    if e['master_seed']!=20261106 or e['reference_sizes']!=[5000,1500,500] or e['reference_ld']!='raw':
        raise ValueError('Original reference experiment settings differ')
    return candidates[0],old

def initialize(source=None):
    from resource_guard import check_resources
    check_resources(HERE,verbose=True)
    if not source and (HERE/'extension.json').exists():source=read(HERE/'extension.json')['source_many_directory']
    olddir,old=discover(source);loci=read(HERE/'loci.json');cohort=old['cohort_config']
    if cohort['half_window_bp']!=500000 or cohort['sample_size_convention']!='N':raise ValueError('Unexpected source window/N convention')
    original=old['source_output_config']
    for k in ('genotype_uri','aux_root','seed','traits','ldl_statin_policy','bucket_uri','resource_id','maf_min','call_rate_min','half_window_bp'):
        if original[k]!=cohort[k]:raise ValueError('Original cohort and in-sample settings differ: '+k)
    screen=copy.deepcopy(cohort)
    screen.update(run_id=cohort['run_id']+'_hla64_screen_v1',loci=loci,reference_sizes=[500,5000],
        max_variants=15000,max_driver_matrix_gib=16,screening_qc_only=True,reuse_completed_associations=False)
    frozen(HERE/'screen/source_config.json',cohort);frozen(HERE/'screen/config.json',screen)
    output=copy.deepcopy(screen);output['run_id']=cohort['run_id']+'_hla64_insample_tol1e4_v1'
    ins=dict(source_batch_directory=str(HERE/'screen'),source_insample_directory=str(olddir),
        batch_config=screen,cohort_config=cohort,output_config=output,reuse_output_config=None,
        sample_chunk_size=4096,cloud_checkpoint_every=4)
    frozen(HERE/'insample/config.json',ins)
    e=read(HERE/'pilot/experiment.json');refout=copy.deepcopy(output);refout['run_id']+=e['output_run_suffix']
    pilot=dict(baseline_fit_run_id='ldl_hla64_insample_tol1e4_v1',source_directory=str(HERE/'insample'),
        source_output_config=output,cohort_config=cohort,output_config=refout,experiment=e)
    frozen(HERE/'pilot/config.json',pilot)
    extension=dict(source_many_directory=str(olddir),source_many_config=old,
        source_many_config_sha256=hashlib.sha256((olddir/'config.json').read_bytes()).hexdigest(),loci=loci,
        expected_baseline_fits=3,expected_reference_fits=90,
        resource_guard_sha256=hashlib.sha256((HERE/'resource_guard.py').read_bytes()).hexdigest())
    frozen(HERE/'extension.json',extension)
    subprocess.run(['Rscript','check_environment.R'],cwd=HERE/'insample',check=True)
    subprocess.run([sys.executable,'initialize.py','--many-source',str(HERE/'pilot')],cwd=HERE/'rsparsepro',check=True)
    subprocess.run([sys.executable,'audit_original_draws.py'],cwd=HERE,check=True)
    print('Ready: HLA only; 1 adjusted LD matrix, 3 baseline + 90 reference fits.',flush=True)
    print('Original 18-locus outputs remain unchanged. Same protected bucket, separate run prefixes.',flush=True)

def status():
    state=read(w.STATE) if w.STATE.exists() else {}
    print('Overall:',state.get('status','not started'),state.get('detail',''))
    for phase,_ in PHASES:
        path=HERE/phase/'batch_state.json';child=read(path) if path.exists() else {}
        print(phase+':',child.get('status','not started'))
        for locus,steps in child.get('loci',{}).items():
            for name,rec in steps.items():
                if rec.get('status')=='running':print('  Running:',locus,name,'log:',str(HERE/phase/rec['log']))
    if (HERE/'reports/completion.json').exists():print(json.dumps(read(HERE/'reports/completion.json'),indent=2))
    return state

def run():
    state=read(w.STATE) if w.STATE.exists() else dict(loci={})
    state.update(status='running',started_at=w.now(),pid=os.getpid())
    try:
        w.recover_orphaned_workers(state)
        for phase,_ in PHASES:
            p=HERE/phase/'batch_state.json'
            if p.exists():
                child=read(p);w.recover_orphaned_workers(child);w.atomic_json(p,child)
        w.save_state(state)
        for phase,script in PHASES+[('_export','export_reports.py')]:
            if w.STOP.exists():raise InterruptedError('Stop requested')
            log=HERE/'logs'/(phase+'-'+uuid.uuid4().hex[:12]+'.log')
            rec=dict(status='running',log=str(log.relative_to(HERE)),started_at=w.now())
            state['loci'].setdefault('_phases',{})[phase]=rec;w.save_state(state)
            def started(pid,token):rec.update(worker_group=pid,worker_token=token);w.save_state(state)
            path=HERE/script if phase=='_export' else HERE/phase/script
            args=[sys.executable,str(path)]+([] if phase=='_export' else ['run'])
            w.say('Starting '+phase+'; log: '+str(log))
            code,seconds=w.execute(args,log,timeout=7*24*3600,heartbeat=60,on_start=started)
            rec.update(status='complete' if code==0 else 'finished_with_issues',returncode=code,elapsed_seconds=seconds);w.save_state(state)
            if code==130:raise InterruptedError('Child stopped')
            # Preparation/model failures remain explicit. Independent later phases
            # still get a chance; final export reports omissions without claiming success.
        c=read(HERE/'reports/completion.json')
        state['status']='complete' if c['complete'] and all(r['returncode']==0 for r in state['loci']['_phases'].values()) else 'finished_with_issues'
        w.save_state(state);status();return int(state['status']!='complete')
    except (KeyboardInterrupt,InterruptedError):state['status']='stopped';w.save_state(state);return 130
    except Exception as ex:state.update(status='needs_attention',detail=str(ex));w.save_state(state);raise

def main():
    ap=argparse.ArgumentParser();ap.add_argument('command',choices=['init','run','status','stop'])
    ap.add_argument('--source-many');a=ap.parse_args();os.chdir(HERE)
    if a.command=='status':status();return 0
    if a.command=='stop':
        w.STOP.touch()
        for phase,_ in PHASES:(HERE/phase/'STOP_AFTER_STEP').touch()
        print('Stop requested at worker boundaries; repeat the launch command to resume.');return 0
    with (HERE/'.overnight.lock').open('w') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise SystemExit('This bundle is already running')
        if a.command=='init':initialize(a.source_many);return 0
        if not (HERE/'extension.json').exists():initialize(a.source_many)
        w.STOP.unlink(missing_ok=True)
        for phase,_ in PHASES:(HERE/phase/'STOP_AFTER_STEP').unlink(missing_ok=True)
        return run()
if __name__=='__main__':
    signal.signal(signal.SIGTERM,w.interrupted);sys.exit(main())
