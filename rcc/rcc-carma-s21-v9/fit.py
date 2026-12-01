"""Simulate paired associations, run native fitting engines, and checkpoint each fit."""
import argparse,importlib.util,json,logging,os,subprocess,sys,time,warnings
from pathlib import Path
import numpy as np
import pandas as pd
from common import BASE,config,freeze,lock,read,atomic_json,commit,verify,progress,seed,task_spec,task_dir,region_dir,hlabel,panels,sha,methods_for,association_seeds
from snp_filtering import subset_truth,validate_indices

def load_ld(path,p):
    R=np.fromfile(path,dtype='<f8')
    if R.size!=p*p:raise ValueError('Wrong LD dimensions')
    R=R.reshape(p,p)
    if not np.isfinite(R).all() or not np.allclose(R,R.T,atol=1e-8) or not np.allclose(R.diagonal(),1,atol=1e-8):raise ValueError('Invalid LD')
    return R

def simulate_associations(R,values,vectors,L,h,architecture_seed,noise_seed,design="unrestricted"):
    """One architecture/noise draw; the caller supplies h2-specific seeds."""
    rng=np.random.default_rng(architecture_seed);p=len(R)
    from causal_sampling import sample_causals
    causal,attempt=sample_causals(R,L,rng,design,config()['simulation']['causal_rejection_max_attempts'])
    normal=np.ones(L) if design!='unrestricted' else rng.standard_normal(L)
    a=np.zeros(p);a[causal]=normal;q=float(np.einsum('i,ij,j->',a,R,a,optimize=False))
    if not np.isfinite(q) or q<=0:raise ValueError('Non-positive genetic variance; no redraw')
    N=config()['simulation']['n_gwas']
    noise=np.einsum('ij,j->i',vectors,np.sqrt(values/N)*np.random.default_rng(noise_seed).standard_normal(p),optimize=False)
    beta=a*np.sqrt(h/((1-h)*q));v=np.einsum('ij,j->i',R,beta,optimize=False)+noise
    gv=float(np.einsum('i,ij,j->',beta,R,beta,optimize=False))
    if not np.isclose(gv/(1+gv),h,rtol=1e-10,atol=1e-12):raise ValueError('h2 scaling failed')
    return dict(causal=causal,direction=a,normal_effects=normal,noise=noise,beta=beta,v=v,Z=np.sqrt(N)*v,realized_h2=gv/(1+gv),causal_sampling_attempts=attempt)

def simulate_task(task):
    t=task_spec(task);d=task_dir(task)/'truth';d.mkdir(parents=True,exist_ok=True)
    if verify(d):return d
    region=region_dir(t['region']);assert verify(region)
    m=read(region/'metadata.json');p=m['p'];N=m['N'];L=t['L_true']
    R=load_ld(region/'in_sample.bin',p)
    with np.load(region/'spectrum.npz') as x:values=x['values'];vectors=x['vectors']
    variants=pd.read_csv(region/'variants.tsv',sep='\t');files=[];draws=[]
    for h in config()['simulation']['h2']:
        architecture_seed,noise_seed=association_seeds(t,h)
        x=simulate_associations(R,values,vectors,L,h,architecture_seed,noise_seed,t['design'])
        causal=x['causal'];base=hlabel(h)+'_base.npz'
        np.savez_compressed(d/base,**{k:x[k] for k in ['causal','direction','noise','normal_effects']})
        tab=pd.DataFrame({'variant_index':np.arange(p),'RSID':variants.variant_id,'causal':np.isin(np.arange(p),causal).astype(int),'beta':x['beta'],'v':x['v'],'Z':x['Z']})
        f=hlabel(h)+'.tsv';tab.to_csv(d/f,sep='\t',index=False,float_format='%.17g');files += [base,f]
        Rc=R[np.ix_(causal,causal)]
        draws.append({'causal_sampling_attempts':x['causal_sampling_attempts'],'design':t['design'],'effect_distribution':'equal_positive' if t['design']!='unrestricted' else 'normal','h2':h,'architecture_seed':architecture_seed,'noise_seed':noise_seed,'causal_indices_zero_based':causal.tolist(),
            'normal_effects_before_scaling':x['normal_effects'].tolist(),'max_abs_causal_correlation':float(np.max(np.abs(Rc-np.eye(L)))) if L>1 else 0,
            'causal_correlation_matrix':Rc.tolist(),'realized_h2':x['realized_h2']})
    atomic_json(d/'metadata.json',{**t,'N':N,'p':p,'residual_variance':1,'z_definition':'sqrt(N)*v; Gaussian, not marginal Wald',
        'fixed_architecture_across_draws':False,'independent_across_h2':True,
        'paired_across_LD_and_methods':True,'draws':draws})
    files.append('metadata.json');commit(d,files,**t);return d

def run_panel(job):
    out=Path(job['output']);out.mkdir(parents=True,exist_ok=True)
    path=out/'job.json';atomic_json(path,job)
    with (out/'r_worker.log').open('a') as log:
        r=subprocess.run(['Rscript','--vanilla',str(BASE/'fit.R'),str(path)],cwd=BASE,stdout=log,stderr=subprocess.STDOUT)
    if r.returncode:
        print((out/'r_worker.log').read_text()[-10000:],flush=True)
        raise RuntimeError(f'R worker exited {r.returncode}; completed methods are archived')


def fit_task(task):
    from storage import TaskArchive,node_scratch,fit_key
    freeze();t=task_spec(task);archive=TaskArchive(task);task_start=time.monotonic()
    with archive.writer():
        if archive.finished():
            print('All attempts already checkpointed; no recomputation.');return
        with node_scratch(task) as out:
            region=region_dir(t['region']);assert verify(region);meta=read(region/'metadata.json')
            if 20*8*meta['p']**2/1024**3>config()['fitting']['max_estimated_fit_memory_gib']:raise RuntimeError('Dense-fit memory guard exceeded')
            truth=archive.restore('truth',out/'truth') if archive.has('truth') else simulate_task(task)
            if not archive.has('truth'):archive.put('truth',truth,{'status':'complete'})
            maps=read(region/'panel_indices.json')
            for h in config()['simulation']['h2']:
                full_truth_path=truth/(hlabel(h)+'.tsv')
                full_truth=pd.read_csv(full_truth_path,sep='\t',float_precision='round_trip')
                for panel in panels(t):
                    archive.refresh()
                    missing=[m for m in methods_for(panel) if not archive.has(fit_key(h,panel,m))]
                    if not missing:continue
                    target=out/hlabel(h)/panel;target.mkdir(parents=True,exist_ok=True)
                    print('Fitting',task,h,panel,missing,flush=True)
                    ids={**t,'h2':h,'panel':panel}
                    indices=validate_indices(maps[panel],meta['p'])
                    panel_truth=subset_truth(full_truth,indices)
                    panel_path=target/'panel_truth.tsv'
                    panel_truth.to_csv(panel_path,sep='\t',index=False,float_format='%.17g')
                    job={'identifiers':ids,'N':meta['N'],'p':len(indices),'p_study':meta['p'],'ld':str(region/(panel+'.bin')),'truth':str(panel_path),'truth_full':str(full_truth_path),'output':str(target),'python':sys.executable,'N_ref':meta['N'] if panel=='in_sample' else int(panel.split('_')[1]) if panel.startswith('ref_') else config()['simulation']['n_reference'],'methods_to_run':missing,'seeds':{m:seed(f'{task}/{h}/{panel}/{m}') for m in missing}}
                    # Restore CARMA once when only its downstream fit is missing.
                    if 'CARMA_SuSiE' in missing and 'CARMA' not in missing:
                        archive.restore(fit_key(h,panel,'CARMA'),target/'CARMA')
                    try:run_panel(job)
                    except BaseException:
                        # Preserve fatal process logs without inventing a terminal fit.
                        archive.put(f'worker_failure/{time.time_ns()}',target,{'panel':panel,'h2':h},require_complete=False)
                        raise
                    archive.refresh()
                    if not all(archive.has(fit_key(h,panel,m)) for m in missing):raise RuntimeError('A native method did not publish its checkpoint')
                    import shutil
                    shutil.rmtree(target) # no per-fit files ever reach shared storage
            archive.refresh();assert archive.finished()
            print('All attempts complete in',archive.pack,'; task wall seconds',time.monotonic()-task_start,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--task',type=int,required=True)
    a=p.parse_args();os.chdir(BASE);fit_task(a.task)
