"""One locus per Slurm job: transient LD, durable per-method checkpoints."""
import argparse,os,shutil,sys,time
from pathlib import Path
from common import (config,freeze,region_summary_dir,task_map,atomic_json,commit,
                    verify,sha,read,lock,progress)
from storage import TaskArchive,node_scratch

SUMMARY_FILES = ['metadata.json','variants.tsv','ld_diagnostics.csv','snp_audit.json',
                 'demography.json','demography.txt','spectrum.json','panel_indices.json']

def locus_tasks(region):return [t['task'] for t in task_map() if t['region']==region]

def finished(region):
    out=region_summary_dir(region)
    return (out/'fits_complete.json').exists() and bool(verify(out,hashes=False)) and all(
        TaskArchive(t).finished() for t in locus_tasks(region))

def retain_summaries(ld,out):
    """Persist only small reproducibility/diagnostic files, never dense arrays."""
    matrices={p.name:sha(p) for p in sorted(ld.glob('*.bin'))}
    matrices['spectrum.npz']=sha(ld/'spectrum.npz')
    identity={'matrix_sha256':matrices,'variants_sha256':sha(ld/'variants.tsv'),'panel_indices_sha256':sha(ld/'panel_indices.json')}
    from source_data import source_root
    original=source_root()/'regions'/out.name/'ld_fingerprint.json'
    if read(original)!=identity:
        raise RuntimeError('Regenerated LD/SNP order/eigendecomposition differ from ORIGINAL v9; no fits will run')
    atomic_json(out/'source_LD_verified.json',{'original':str(original),'sha256':sha(original),'exact_match':True})
    fingerprint=out/'ld_fingerprint.json'
    if fingerprint.exists() and read(fingerprint)!=identity:
        raise RuntimeError('Regenerated LD differs from the saved fingerprint; refusing to mix datasets')
    if verify(out):return
    for name in SUMMARY_FILES:
        target=out/name;temp=target.with_suffix(target.suffix+'.partial')
        shutil.copy2(ld/name,temp);os.replace(temp,target)
    atomic_json(fingerprint,identity)
    commit(out,SUMMARY_FILES+['ld_fingerprint.json','source_LD_verified.json'])

def run_locus(region):
    if not 1<=region<=config()['simulation']['n_regions']:raise ValueError('Invalid locus')
    freeze();out=region_summary_dir(region);out.mkdir(parents=True,exist_ok=True)
    with lock(out/'locus.lock'):
        if finished(region):print('Locus already complete; no LD regeneration.');return
        tasks=locus_tasks(region)
        # Recover a crash after the final task checkpoint but before the locus marker.
        if verify(out) and all(TaskArchive(t).finished() for t in tasks):
            for t in tasks:TaskArchive(t).audit()
            atomic_json(out/'fits_complete.json',{'region':region,'tasks':tasks,'verified':True})
            return
        started=time.monotonic()
        try:
            with node_scratch(region) as scratch:
                ld=scratch/'ld'
                old={k:os.environ.get(k) for k in ['RCC_REGION_SCRATCH','RCC_REGION_ID']}
                os.environ.update(RCC_REGION_SCRATCH=str(ld),RCC_REGION_ID=str(region))
                try:
                    from generate import generate_region
                    from fit import fit_task
                    progress(out,'generating_node_local_LD')
                    generate_region(region)
                    retain_summaries(ld,out)
                    for task in tasks:
                        progress(out,'fitting',task=task)
                        fit_task(task)
                    if not all(TaskArchive(t).finished() for t in tasks):
                        raise RuntimeError('Incomplete locus checkpoints')
                    atomic_json(out/'fits_complete.json',{'region':region,'tasks':tasks,
                        'verified':True,'elapsed_seconds':time.monotonic()-started})
                finally:
                    # A SNP shortage/fatal generation failure still leaves a small audit.
                    if (ld/'snp_audit.json').exists() and not (out/'snp_audit.json').exists():
                        shutil.copy2(ld/'snp_audit.json',out/'snp_audit.json')
                    for k,v in old.items():
                        if v is None:os.environ.pop(k,None)
                        else:os.environ[k]=v
            progress(out,'complete_LD_removed',elapsed_seconds=time.monotonic()-started)
        except BaseException as exc:
            progress(out,'interrupted_or_failed',error=f'{type(exc).__name__}: {exc}')
            raise

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--region',type=int,required=True)
    run_locus(p.parse_args().region)
