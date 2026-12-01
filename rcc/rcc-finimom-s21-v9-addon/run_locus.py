"""Regenerate and verify LD, restore original v from packs, fit only FiniMOM."""
import argparse, os, shutil, subprocess
import numpy as np
import pandas as pd
from addon import ROOT, OUTPUT, connect, freeze, read, write, digest, completed, save_result, score

def main(base, region):
    c = connect(base); binding = freeze(c)
    from storage import TaskArchive, node_scratch
    from generate import generate_region
    from snp_filtering import subset_truth, validate_indices
    from fit import load_ld
    tasks = [t for t in c.task_map() if t['region']==region]
    if not tasks: raise ValueError('Unknown locus')
    with c.lock(OUTPUT/f'locus_{region:03d}.lock'):
        if all(completed(t['task'],p,binding) for t in tasks for p in c.panels(t)):
            print('Already checkpointed; no regeneration'); return
        original = c.region_summary_dir(region)
        if not c.verify(original): raise RuntimeError('Original locus summary missing')
        expected = read(original/'ld_fingerprint.json')
        # Fail before expensive generation if the original draw archives are unavailable.
        archives = {t['task']:TaskArchive(t['task']) for t in tasks}
        if not all(a.finished() for a in archives.values()): raise RuntimeError('Original locus fits/truth incomplete')
        with node_scratch(region) as scratch:
            ld = scratch/'ld'
            os.environ.update(RCC_REGION_SCRATCH=str(ld),RCC_REGION_ID=str(region))
            generate_region(region)
            actual = dict(matrix_sha256={p.name:digest(p) for p in sorted(ld.glob('*.bin'))},
                          variants_sha256=digest(ld/'variants.tsv'),panel_indices_sha256=digest(ld/'panel_indices.json'))
            actual['matrix_sha256']['spectrum.npz'] = digest(ld/'spectrum.npz')
            if actual != expected: raise RuntimeError('LD fingerprint mismatch; refusing an unpaired comparison')
            write(OUTPUT/'loci'/f'region_{region:03d}.json',dict(binding=binding,matched=True,fingerprint=actual))
            meta = read(ld/'metadata.json'); maps = read(ld/'panel_indices.json')
            for t in tasks:
                task = t['task']; archive = archives[task]
                truth = archive.restore('truth',scratch/f'truth_{task}')
                for h in c.config()['simulation']['h2']:
                    full = pd.read_csv(truth/(c.hlabel(h)+'.tsv'),sep='\t',float_precision='round_trip')
                    for panel in c.panels(t):
                        if completed(task,panel,binding): continue
                        folder = scratch/f'fit_{task}_{panel}'; folder.mkdir()
                        indices = validate_indices(maps[panel],meta['p'])
                        tab = subset_truth(full,indices); tp = folder/'panel_truth.tsv'
                        tab.to_csv(tp,sep='\t',index=False,float_format='%.17g')
                        job = dict(identifiers=dict(t,h2=h,panel=panel),N=meta['N'],p=len(indices),p_study=meta['p'],
                                   addon_root=str(ROOT),truth=str(tp),ld=str(ld/(panel+'.bin')),output=str(folder),
                                   seed=c.seed(f'{task}/{h}/{panel}/FiniMOM'))
                        write(folder/'job.json',job)
                        print('FiniMOM:',task,panel,flush=True)
                        with (folder/'worker.log').open('w') as log:
                            r = subprocess.run(['Rscript','--vanilla',str(ROOT/'worker.R'),str(folder/'job.json')],
                                               stdout=log,stderr=subprocess.STDOUT)
                        if r.returncode:
                            # Process failures/timeouts are not terminal statistical results; resume retries them.
                            failure = OUTPUT/'failures'/f'task_{task:04d}_{panel}.log'
                            failure.parent.mkdir(exist_ok=True); shutil.copyfile(folder/'worker.log',failure)
                            raise RuntimeError('R process failed; see '+str(failure))
                        row = read(folder/'summary.json'); details = []; diagnostics = {}
                        if row['status']=='completed_unassessed':
                            native = read(folder/'native.json'); sets = native['sets']
                            # jsonlite auto-unboxes length-one integer vectors.
                            sets = [s if isinstance(s,list) else [s] for s in sets]
                            pp = pd.read_csv(folder/'pip.tsv',sep='\t')
                            if not np.array_equal(pp.variant_index,tab.variant_index) or not np.array_equal(pp.study_variant_index,indices):
                                raise RuntimeError('PIP index mismatch')
                            row,details = score(row,sets,pp.pip.to_numpy(),load_ld(job['ld'],len(indices)),tab,full)
                            diagnostics = native['diagnostics']
                        else: row['scored'] = False
                        write(folder/'evaluation.json',dict(binding=binding,row=row,credible_sets=details,diagnostics=diagnostics,
                             original_truth_sha256=archive.index['records']['truth']['sha256'],
                             original_ld_fingerprint_sha256=digest(original/'ld_fingerprint.json')))
                        save_result(folder,task,panel); shutil.rmtree(folder)
            print('Locus complete; temporary LD removed on exit',region,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--region',type=int,required=True)
    a=p.parse_args();main(a.base,a.region)
