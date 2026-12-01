#!/usr/bin/env python3
"""Sequential, immutable-input refits. No Hail session and no new participant draws."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='2'
import argparse, fcntl, gzip, hashlib, json, shutil, signal, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import source_data as s
import prepare_real_data as p
from ld_core import file_sha, atomic_json
from reference_core import read_samples, raw_reference
HERE=Path(__file__).resolve().parent
METHODS=['RSS','IW','RSparsePro']

def read(path): return json.loads(Path(path).read_text())
def say(message): print(time.strftime('%Y-%m-%d %H:%M:%S'),message,flush=True)
def settings(): return read(HERE/'settings.json')
def config(): return read(HERE/'config.json')
def code_hashes():
    paths=list(HERE.glob('*.py'))+list(HERE.glob('*.R'))+[HERE/'settings.json',HERE/'simulation_config.json']
    paths+=list((HERE/'vendor').glob('*'))+list((HERE/'packages').glob('*.tar.gz'))
    return {str(x.relative_to(HERE)):file_sha(x) for x in sorted(paths) if x.is_file()}
def target(c): return p.Store(c['output_config'])
def jobs(c):
    for locus in c['loci']:
        yield locus,0,0
        for rep in range(1,c['replications']+1):
            for n in c['reference_sizes']: yield locus,rep,n
def role_for(c,locus):return c['locus_sources'][locus]
def fingerprint(c):return p.digest(p.encoded({k:c[k] for k in ['code','fitting','rsparsepro','environment','source_specifications']}))
def ensure_environment(c):
    if c['code']!=code_hashes():raise ValueError('Bundle code changed after initialization; use a new run rather than mixing results.')
    subprocess.run(['Rscript','environment.R','check'],cwd=HERE,check=True)
    if c['environment']!=read(HERE/'environment.json'):raise ValueError('R/Python environment differs')
    if c['python_versions']!=python_versions():raise ValueError('Python packages changed; restore the recorded environment')
def python_versions():
    import scipy
    return dict(python=sys.version.split()[0],numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__)

def init():
    e=settings();resource_check(e)
    subprocess.run(['Rscript','environment.R','record'],cwd=HERE,check=True)
    if (HERE/'config.json').exists():
        c=config();ensure_environment(c)
        if c['settings']!=e:raise ValueError('Settings changed')
        return c
    sim=read(HERE/'simulation_config.json');sources={};specs={};cohort=None
    for role,entry in e['sources'].items():
        st=p.Store(dict(bucket_uri=e['bucket_uri'],run_id=entry['run_id']))
        raw=st.get('specification.json');old=json.loads(raw)
        if entry.get('sha256') and p.digest(raw)!=entry['sha256']:raise ValueError('Original specification checksum differs: '+role)
        exp=old['experiment']
        if (old['output_config']['run_id']!=entry['run_id'] or exp['master_seed']!=20261106
            or exp['reference_sizes']!=[5000,1500,500] or exp['reference_ld']!='raw'
            or exp['call_rate_min']!=.98 or exp['replications']<e['replications']):
            raise ValueError('Unexpected original experiment: '+role)
        old={k:old[k] for k in ['experiment','source_output_config','cohort_config','output_config']}
        directory=HERE/'source-configs'/role;directory.mkdir(parents=True,exist_ok=True)
        s.frozen(directory/'config.json',p.encoded(old))
        sources[role]=dict(directory=str(directory),config=old,config_sha256=file_sha(directory/'config.json'))
        specs[role]=dict(run_id=entry['run_id'],sha256=p.digest(raw))
    c=dict(settings=e,loci=e['loci'],replications=e['replications'],reference_sizes=[5000,1500,500],
        maximum_variants=e['maximum_variants'],sources=sources,locus_sources=e['locus_sources'],
        source_specifications=specs,code=code_hashes(),environment=read(HERE/'environment.json'),python_versions=python_versions(),
        fitting=sim['fitting'],rsparsepro=sim['rsparsepro'],output_config=dict(bucket_uri=e['bucket_uri'],run_id=e['run_id']))
    # Freeze the actual saved participant lists, not merely a seed that might differ by cohort.
    for role in sources:
        source=s.Source(c,role);ids=source.ids()
        if len(ids)!=121469:raise ValueError('Expected original 121469-person cohort')
        if cohort is not None and ids!=cohort:raise ValueError('Source cohorts differ')
        cohort=ids
    audit=[]
    for locus in c['loci']:
        source=s.Source(c,role_for(c,locus));meta,v,a=source.input(locus);source.manifest(locus)
        for rep in range(1,c['replications']+1):
            for n in c['reference_sizes']:
                panel,_=source.panel(locus,rep,n)
                audit.append(dict(locus=locus,replication=rep,n_reference=n,
                    sample_sha256=panel['identity']['sample_sha256'],ld_sha256=panel['ld_sha256'],p_retained=panel['p_retained']))
        say(locus+': original association, adjusted-LD manifest and all participant draws verified')
    c['cohort_sha256']=p.digest(p.encoded(cohort));c['fingerprint']=fingerprint(c)
    # No host paths in the scientific specification: resume can restore on a new app.
    spec={k:c[k] for k in ['settings','source_specifications','code','environment','python_versions','fitting','rsparsepro','cohort_sha256','fingerprint']}
    target(c).put('specification.json',p.encoded(spec),frozen=True)
    atomic_json(HERE/'config.json',c)
    pd.DataFrame(audit).to_csv(HERE/'source_pairing_audit.tsv',sep='\t',index=False)
    target(c).put('source_pairing_audit.tsv',(HERE/'source_pairing_audit.tsv').read_bytes(),frozen=True)
    (HERE/'run_root.txt').write_text(target(c).root+'\n')
    say(f'Ready: {len(c["loci"])} loci; {len(list(jobs(c)))*3} fits, including fresh in-sample fits.')
    return c

def resource_check(c):
    from resource_guard import memory_snapshot
    m=memory_snapshot();hla=c.get('maximum_variants',5000)>5000
    if m['effective_total_gib']<(56 if hla else 13):raise RuntimeError('Use a 64 GB master for HLA, or a 16 GB master for the other bundles')
    if m['available_gib']<(40 if hla else 6):raise RuntimeError('Insufficient available memory. Stop other analyses/Spark jobs and resume.')
    if shutil.disk_usage(HERE).free<25*1024**3:raise RuntimeError('Need at least 25 GiB free disk')

def signature(c,panel,method):
    return p.digest(p.encoded(dict(fingerprint=c['fingerprint'],method=method,locus=panel['locus'],
        replication=panel['replication'],n_reference=panel['n_reference'],ld=panel['ld_sha256'],
        variants=panel['variants_sha256'],associations=panel['associations_sha256'],keep=panel['retained_indices_1based'])))

def check_fit(c,folder,method,restore=True):
    key=str(folder.relative_to(HERE/'results'));marker=folder/'complete.json';st=target(c)
    if not marker.exists() and restore:
        raw=st.get('results/'+key+'/complete.json',optional=True)
        if raw:
            record=json.loads(raw)
            for name,digest in record['files'].items():
                data=st.get('results/'+key+'/'+name)
                if p.digest(data)!=digest:raise ValueError('Cloud fit checksum failed')
                s.atomic_bytes(folder/name,data)
            s.atomic_bytes(marker,raw)
    if not marker.exists():return None
    rec=read(marker)
    if rec['fingerprint']!=c['fingerprint'] or rec['method']!=method:raise ValueError('Saved fit settings differ')
    for name,digest in rec['files'].items():
        if file_sha(folder/name)!=digest:raise ValueError('Saved fit checksum differs: '+str(folder/name))
    panel_file=folder.parent/'panel.json'
    if not panel_file.exists() and restore:
        raw=st.get('results/'+str(folder.parent.relative_to(HERE/'results'))+'/panel.json')
        s.atomic_bytes(panel_file,raw)
    if not panel_file.exists():raise ValueError('Fit is missing its input identity')
    panel=read(panel_file);row=read(folder/'summary.json')
    if rec['signature']!=signature(c,panel,method) or row['signature']!=rec['signature']:
        raise ValueError('Checkpoint input identity differs')
    if row['locus']!=panel['locus'] or row['replication']!=panel['replication'] or row['method']!=method:
        raise ValueError('Checkpoint belongs to another fit')
    return row

def prepare(c,locus,rep,n):
    source=s.Source(c,role_for(c,locus));meta,v,a=source.input(locus)
    key=s.case_key(locus,rep,n);work=HERE/'work'/key;work.mkdir(parents=True,exist_ok=True)
    binary=work/'ld.bin';keep=None
    if rep:
        old,chosen=source.panel(locus,rep,n);keep=np.array(old['retained_indices_1based'])-1
        expected=old['ld_sha256']
        if not binary.exists() or file_sha(binary)!=expected:
            bed=source.genotypes(locus,v);lookup={x:i for i,x in enumerate(bed.ids)}
            g=read_samples(bed,[lookup[x] for x in chosen]);R,qc=raw_reference(g,.98);del g
            if not np.array_equal(np.flatnonzero(qc['keep']),keep):raise ValueError('Original reference SNP mask differs; no redraw or thinning permitted')
            R.astype('<f8',copy=False).tofile(work/'ld.bin.partial');del R
            if file_sha(work/'ld.bin.partial')!=expected:
                raise ValueError('Reconstructed raw LD checksum differs from original. No fits run; inspect NumPy/BLAS environment.')
            (work/'ld.bin.partial').replace(binary)
        sample_hash=old['identity']['sample_sha256']
    else:
        keep=np.arange(len(v));fm=source.manifest(locus)['matrices']['in_sample_adjusted']
        receipt=work/'matrix_receipt.json'
        if not (binary.exists() and receipt.exists() and read(receipt)['source_sha']==fm['sha256'] and file_sha(binary)==read(receipt)['binary_sha']):
            path=s.download(source.store('source_output_config'),fm,work/'adjusted.tsv.gz')
            with gzip.open(path,'rt') as f:R=np.loadtxt(f)
            if R.shape!=(len(v),len(v)):raise ValueError('Adjusted LD dimensions differ')
            R.astype('<f8',copy=False).tofile(work/'ld.bin.partial');del R
            (work/'ld.bin.partial').replace(binary)
            atomic_json(receipt,dict(source_sha=fm['sha256'],binary_sha=file_sha(binary)))
            path.unlink()
        expected=file_sha(binary);sample_hash=c['cohort_sha256']
    panel=dict(locus=locus,replication=rep,n_reference=n if rep else meta['n_gwas'],n_gwas=meta['n_gwas'],
        p_full=len(v),p_retained=len(keep),retained_indices_1based=(keep+1).tolist(),ld_sha256=expected,
        variants_sha256=meta['variants_sha256'],associations_sha256=meta['associations_sha256'],sample_sha256=sample_hash,
        reference_ld='raw' if rep else 'in_sample_adjusted')
    out=HERE/'results'/key;out.mkdir(parents=True,exist_ok=True);s.frozen(out/'panel.json',p.encoded(panel))
    target(c).put('results/'+key+'/panel.json',p.encoded(panel),frozen=True)
    # v, NOT beta/SE, is the shared association input. Full-cohort N is unchanged.
    tab=pd.DataFrame(dict(variant_id=v.variant_id.iloc[keep].to_numpy(),study_variant_index=keep,
        position=v.position.iloc[keep].to_numpy(),v=a.v.iloc[keep].to_numpy()))
    tab['z']=np.sqrt(meta['n_gwas'])*tab.v
    tab.to_csv(work/'input.tsv',sep='\t',index=False,float_format='%.17g')
    for method in METHODS:
        folder=out/method;folder.mkdir(exist_ok=True)
        seed=int(hashlib.sha256(f'20261121:{locus}:{rep}:{n}:{method}'.encode()).hexdigest()[:7],16)
        job=dict(panel=panel,method=method,ld=str(binary),input=str(work/'input.tsv'),output=str(folder),
            seed=seed,signature=signature(c,panel,method),fingerprint=c['fingerprint'])
        atomic_json(work/(method+'.json'),job)
    say(key+': saved inputs verified; shared z=sqrt(N)*v')

def publish_fit(c,folder,method):
    if check_fit(c,folder,method,restore=False) is None:raise RuntimeError('Worker did not create a complete fit')
    key=str(folder.relative_to(HERE/'results'));rec=read(folder/'complete.json');st=target(c)
    for name in rec['files']:
        st.blob('results/'+key+'/'+name).upload_from_filename(str(folder/name))
    st.put('results/'+key+'/complete.json',p.encoded(rec))

def run_process(args,log,timeout=48*3600):
    log.parent.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    if args[0]=='Rscript':
        for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):env[name]='1'
    with log.open('a') as stream:
        child=subprocess.Popen(args,cwd=HERE,stdout=stream,stderr=subprocess.STDOUT,env=env,start_new_session=True)
        start=time.monotonic();heartbeat=start
        try:
            while child.poll() is None:
                time.sleep(2)
                if time.monotonic()-heartbeat>=60:
                    say(f'Running {log.relative_to(HERE)}: {(time.monotonic()-start)/60:.1f} min');heartbeat=time.monotonic()
                if time.monotonic()-start>timeout:raise TimeoutError('Worker exceeded 48-hour limit')
        except BaseException:
            os.killpg(child.pid,signal.SIGTERM)
            try:child.wait(timeout=20)
            except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL);child.wait()
            raise
    return child.returncode

def run(c):
    ensure_environment(c);errors=[];state=dict(status='running',pid=os.getpid());atomic_json(HERE/'state.json',state)
    st=target(c)
    for locus,rep,n in jobs(c):
        if (HERE/'STOP_AFTER_FIT').exists():
            state.update(status='stopped');atomic_json(HERE/'state.json',state);return 130
        key=s.case_key(locus,rep,n);out=HERE/'results'/key
        state.update(current=key);atomic_json(HERE/'state.json',state)
        pending=[]
        for method in METHODS:
            old=check_fit(c,out/method,method)
            if old is None or old['status']=='error':pending.append(method)
            else:publish_fit(c,out/method,method) # also repair an interrupted upload
        if not pending:say(key+': checkpoint restored; no LD or fitting');continue
        resource_check(c)
        log=HERE/'logs'/key/'prepare.log'
        if run_process([sys.executable,'pipeline.py','prepare','--locus',locus,'--rep',str(rep),'--n',str(n)],log):
            errors.append(dict(case=key,step='prepare',log=str(log.relative_to(HERE))));continue
        for method in pending:
            if (HERE/'STOP_AFTER_FIT').exists():
                state.update(status='stopped');atomic_json(HERE/'state.json',state);return 130
            resource_check(c);state.update(method=method);atomic_json(HERE/'state.json',state)
            job=HERE/'work'/key/(method+'.json');log=HERE/'logs'/key/(method+'.log')
            cmd=['Rscript','fit_one.R',str(job)] if method!='RSparsePro' else [sys.executable,'fit_rp.py',str(job)]
            say(key+' / '+method+' START')
            code=run_process(cmd,log)
            if code or not (out/method/'complete.json').exists():
                errors.append(dict(case=key,step=method,returncode=code,log=str(log.relative_to(HERE))));continue
            publish_fit(c,out/method,method)
            say(key+' / '+method+' '+read(out/method/'summary.json')['status'])
        # Only this bundle's temporary matrices are removed. Original saved LD stays untouched.
        shutil.rmtree(HERE/'work'/key,ignore_errors=True)
        if not rep or n==500:run_process([sys.executable,'reports.py'],HERE/'logs/reports.log')
    atomic_json(HERE/'issues.json',errors)
    rc=run_process([sys.executable,'reports.py','--zip'],HERE/'logs/reports.log')
    completion=read(HERE/'reports/completion.json') if (HERE/'reports/completion.json').exists() else {}
    state.update(status='complete' if not errors and not rc and completion.get('complete') else 'finished_with_issues',issues=errors)
    atomic_json(HERE/'state.json',state);say(state['status']);print(json.dumps(completion,indent=2),flush=True)
    return 0 if state['status']=='complete' else 1

def main():
    ap=argparse.ArgumentParser();ap.add_argument('command',choices=['init','run','status','stop','prepare'])
    ap.add_argument('--locus');ap.add_argument('--rep',type=int);ap.add_argument('--n',type=int);a=ap.parse_args();os.chdir(HERE)
    if a.command=='stop':(HERE/'STOP_AFTER_FIT').touch();return 0
    if a.command=='status':
        for name in ['state.json','reports/completion.json']:
            if (HERE/name).exists():print(name, json.dumps(read(HERE/name),indent=2))
        return 0
    if a.command=='prepare':prepare(config(),a.locus,a.rep,a.n);return 0
    # One active experiment per machine, including different bundle directories.
    with (Path.home()/'.ldl_simulation_matched.lock').open('w') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise SystemExit('Another matched LDL bundle is running on this machine. Use start_regular_queue.sh.')
        c=init()
        if a.command=='init':return 0
        (HERE/'STOP_AFTER_FIT').unlink(missing_ok=True)
        return run(c)
if __name__=='__main__':
    def interrupted(*args):raise KeyboardInterrupt()
    signal.signal(signal.SIGTERM,interrupted)
    try:sys.exit(main())
    except KeyboardInterrupt:
        atomic_json(HERE/'state.json',dict(status='interrupted'));sys.exit(130)
    except Exception as error:
        # Preserve a useful status even when a global preflight/network failure
        # occurs outside a worker. Preparation workers must not overwrite it.
        if len(sys.argv)<2 or sys.argv[1] not in ('prepare','status'):
            atomic_json(HERE/'state.json',dict(status='needs_attention',detail=str(error)))
        raise
