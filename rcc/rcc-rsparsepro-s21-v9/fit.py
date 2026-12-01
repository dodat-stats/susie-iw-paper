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
    normal=rng.standard_normal(L)  # Gaussian relative effects in both experiments.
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
        draws.append({'causal_sampling_attempts':x['causal_sampling_attempts'],'design':t['design'],'effect_distribution':'normal','h2':h,'architecture_seed':architecture_seed,'noise_seed':noise_seed,'causal_indices_zero_based':causal.tolist(),
            'normal_effects_before_scaling':x['normal_effects'].tolist(),'max_abs_causal_correlation':float(np.max(np.abs(Rc-np.eye(L)))) if L>1 else 0,
            'causal_correlation_matrix':Rc.tolist(),'realized_h2':x['realized_h2']})
    atomic_json(d/'metadata.json',{**t,'N':N,'p':p,'residual_variance':1,'z_definition':'sqrt(N)*v; Gaussian, not marginal Wald',
        'fixed_architecture_across_draws':False,'independent_across_h2':True,
        'paired_across_LD_and_methods':True,'draws':draws})
    files.append('metadata.json');commit(d,files,**t);return d

def standard_row(job,method):
    return {**job['identifiers'],'method':method,'status':'error','N':job['N'],'p':job['p'],'p_study':job['p_study'],'eta0':None,'eta0_is_infinite':False,'lambda':None,'mismatch_variance':None,'model_L':None,'n_cs':None,'elapsed_seconds':None,'fallback_single_effect':False,'warnings':'','error':''}

def run_rsparsepro(job,method='RSparsePro'):
    """Call unchanged upstream adaptive_train; instrument its final model/status."""
    assert method in ('RSparsePro','RSparsePro relaxed')
    settings=dict(config()['rsparsepro'])
    if method=='RSparsePro relaxed': settings['maxldthres']=1.0
    out=Path(job['output'])/method;out.mkdir(parents=True,exist_ok=True)
    if verify(out):return
    spec=importlib.util.spec_from_file_location('rsparsepro_pinned',BASE/'packages/RSparsePro_LD/rsparsepro_ld.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    original=module.RSparsePro;state={'last':None,'trace':[]}
    class Tracked(original):
        def __init__(self,*args,**kwargs):
            super().__init__(*args,**kwargs);state['last']=self;self.audit_ld=args[2]
        def train(self,*args,**kwargs):
            self.iterations=0
            ok=super().train(*args,**kwargs);self.final_converged=bool(ok)
            state['trace'].append({'K':int(self.k),'mismatch_variance':float(self.vare),'converged':bool(ok),'iterations':self.iterations})
            return ok
        def infer_q_beta(self,*args,**kwargs):
            # Exactly one call per native outer iteration; no algorithm changes.
            self.iterations+=1
            return super().infer_q_beta(*args,**kwargs)
        def get_effect(self,*args,**kwargs):
            result=super().get_effect(*args,**kwargs)
            eff,eg,em=result
            if state['trace']:
                state['trace'][-1].update(n_cs=len(eff),
                    between_lead_max_abs_r=float(module.get_eff_maxld(eff,self.audit_ld)),
                    within_set_min_abs_r=float(module.get_eff_minld(eff,self.audit_ld)),
                    ordered=bool(module.get_ordered(em)))
            return result
    module.RSparsePro=Tracked
    row=standard_row(job,method);row['settings']=settings;start=time.monotonic();files=['summary.json']
    logging.basicConfig(filename=out/'algorithm.log',level=logging.INFO,filemode='w',force=True)
    fit_start=None;fit_elapsed=None
    try:
        R=load_ld(job['ld'],job['p']);tab=pd.read_csv(job['truth'],sep='\t')
        assert np.array_equal(tab.variant_index,np.arange(job['p']))
        z=tab.Z.to_numpy();np.testing.assert_allclose(z,np.sqrt(job['N'])*tab.v,rtol=1e-12,atol=1e-12)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            fit_start=time.monotonic()
            eff,eg,em,pip,ztilde=module.adaptive_train(z,R,**settings)
            fit_elapsed=time.monotonic()-fit_start
        model=state['last'];pip=np.asarray(pip)
        if not np.isfinite(pip).all() or np.any((pip<0)|(pip>1)) or not np.isfinite(model.gamma).all() or not np.isfinite(ztilde).all():raise ValueError('Nonfinite/invalid RSparsePro output')
        sets=[list(map(int,x)) for x in eff.values()]
        if any(any(j<0 or j>=job['p'] for j in cs) for cs in sets):raise ValueError('Invalid credible-set SNP indices')
        row.update(status='converged' if model.final_converged else 'nonconverged',model_L=int(model.k),n_cs=len(sets),mismatch_variance=float(model.vare),fallback_single_effect=bool(model.k==1 and config()['rsparsepro']['K']>1),warnings=' | '.join(str(w.message) for w in caught),pip_definition='native max(component assignment), rounded to 4 decimals')
        study_indices=tab.study_variant_index.to_numpy(dtype=int)
        pd.DataFrame({'variant_index':np.arange(job['p']),'study_variant_index':study_indices,'pip':pip,'pip_unrounded_max':model.gamma.max(axis=1)}).to_csv(out/'pip.tsv',sep='\t',index=False)
        atomic_json(out/'credible_sets.json',{'indexing':'sets are panel indices; study_sets are full-study indices','sets':sets,'study_sets':[study_indices[cs].tolist() for cs in sets]})
        np.savez_compressed(out/'posterior.npz',study_variant_indices=study_indices,gamma=model.gamma,beta_mu=model.beta_mu,z_estimated=ztilde,pip_native=pip)
        files+=['pip.tsv','credible_sets.json','posterior.npz']
    except Exception as exc:row['error']=f'{type(exc).__name__}: {exc}'
    row['wrapper_elapsed_seconds']=time.monotonic()-start
    row['elapsed_seconds']=fit_elapsed if fit_elapsed is not None else (time.monotonic()-fit_start if fit_start is not None else None)
    row['timing_scope']='model_fitting_and_CS_construction; excludes input_loading_output_writing'
    row['niter']=state['trace'][-1]['iterations'] if state['trace'] else None
    row['total_rsparsepro_iterations']=sum(x['iterations'] for x in state['trace']) if state['trace'] else None
    row['n_training_attempts']=len(state['trace'])
    row['max_iter']=settings['maxite'];row['convergence_tol']=settings['eps']
    row['reached_iteration_cap']=row['niter']>=settings['maxite'] if row['niter'] is not None else None
    row['reported_convergence']=row['status']
    row['convergence_basis']='RSparsePro_final_training_attempt'
    atomic_json(out/'summary.json',row);atomic_json(out/'tuning_trace.json',state['trace']);files+=['tuning_trace.json','algorithm.log']
    logging.shutdown();commit(out,files,status=row['status']);print('Saved',method,row['status'],flush=True)

def run_panel(job):
    """Native methods checkpoint independently, including from inside the R worker."""
    out=Path(job['output']);out.mkdir(parents=True,exist_ok=True);path=out/'job.json';atomic_json(path,job)
    native=[m for m in job['methods_to_run'] if not m.startswith('RSparsePro')]
    if native:
        with (out/'r_worker.log').open('a') as log:
            r=subprocess.run(['Rscript','--vanilla',str(BASE/'fit.R'),str(path)],cwd=BASE,stdout=log,stderr=subprocess.STDOUT)
        if r.returncode:
            print((out/'r_worker.log').read_text()[-10000:],flush=True)
            raise RuntimeError(f'R worker exited {r.returncode}; completed methods are archived')
    for method in [m for m in job['methods_to_run'] if m.startswith('RSparsePro')]:
        with (out/'rsparsepro_worker.log').open('a') as log:
            r=subprocess.run([sys.executable,str(BASE/'fit.py'),'--rsparsepro-worker',str(path),'--method',method],cwd=BASE,stdout=log,stderr=subprocess.STDOUT)
        if r.returncode:
            print((out/'rsparsepro_worker.log').read_text()[-10000:],flush=True)
            raise RuntimeError(f'RSparsePro worker exited {r.returncode}; completed methods are archived')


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
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--task',type=int);g.add_argument('--rsparsepro-worker',type=Path)
    p.add_argument('--method',default='RSparsePro',choices=['RSparsePro','RSparsePro relaxed'])
    a=p.parse_args();os.chdir(BASE)
    if a.rsparsepro_worker:
        job=read(a.rsparsepro_worker);run_rsparsepro(job,a.method)
        from storage import checkpoint_job
        checkpoint_job(job,a.method)
    else:fit_task(a.task)
