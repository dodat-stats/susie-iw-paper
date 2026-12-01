"""Restore original associations, run native SER fits, and checkpoint each fit."""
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

def run_panel(job):
    """Native methods checkpoint independently, including from inside the R worker."""
    out=Path(job['output']);out.mkdir(parents=True,exist_ok=True);path=out/'job.json';atomic_json(path,job)
    native=job['methods_to_run'];assert native==['SER']
    if native:
        with (out/'r_worker.log').open('a') as log:
            r=subprocess.run(['Rscript','--vanilla',str(BASE/'fit.R'),str(path)],cwd=BASE,stdout=log,stderr=subprocess.STDOUT)
        if r.returncode:
            print((out/'r_worker.log').read_text()[-10000:],flush=True)
            raise RuntimeError(f'R worker exited {r.returncode}; completed methods are archived')

def attach_fallback_audit(source,t,h,panel,target):
    """Read a predetermined small subset of original fallback posteriors."""
    from storage import fit_key
    audit=config()['ser']['validation_against_v9_fallback']
    if t['region']!=audit['region'] or t['draw']!=audit['draw'] or t['L_true'] not in audit['L_true']:
        return None
    for method in ['IW','IW100']:
        key=fit_key(h,panel,method)
        if not source.has(key):continue
        meta=source.index['records'][key]['metadata']
        if not (meta.get('fallback_single_effect') is True and meta.get('status')=='converged'):continue
        with source.report_record(key) as old:
            manifest=read(old/'complete.json')
            paths={}
            for name in ['pip.tsv','credible_sets.json']:
                if sha(old/name)!=manifest['files'][name]:raise RuntimeError('Original fallback checksum failed')
                path=target/('original_fallback_'+name)
                path.write_bytes((old/name).read_bytes());paths['pip' if name=='pip.tsv' else 'sets']=str(path)
        return {**paths,'method':method,'tolerance':audit['pip_absolute_tolerance']}
    return None


def fit_task(task):
    from storage import TaskArchive,node_scratch,fit_key
    freeze();t=task_spec(task);archive=TaskArchive(task);task_start=time.monotonic()
    with archive.writer():
        if archive.finished():
            print('All attempts already checkpointed; no recomputation.');return
        with node_scratch(task) as out:
            region=region_dir(t['region']);assert verify(region);meta=read(region/'metadata.json')
            if 20*8*meta['p']**2/1024**3>config()['fitting']['max_estimated_fit_memory_gib']:raise RuntimeError('Dense-fit memory guard exceeded')
            from source_data import SourceArchive
            source=SourceArchive(task)
            truth=(archive.restore('truth',out/'truth') if archive.has('truth')
                   else source.restore('truth',out/'truth'))
            with source.record('truth') as original:
                if read(truth/'complete.json')!=read(original/'complete.json'):
                    raise RuntimeError('Saved add-on truth differs from original v9')
            if not archive.has('truth'):archive.put('truth',truth,{'status':'complete'})
            maps=read(region/'panel_indices.json')
            for h in config()['simulation']['h2']:
                full_truth_path=truth/(hlabel(h)+'.tsv')
                full_truth=pd.read_csv(full_truth_path,sep='\t',float_precision='round_trip')
                for panel in panels():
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
                    job['fallback_audit']=attach_fallback_audit(source,t,h,panel,target)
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
