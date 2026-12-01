"""Compare actual participant lists to the old ten-draw run before any extraction."""
import gzip,hashlib,io,json,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'pilot'))
import prepare_real_data as p
from reference_core import draw_indices
import pandas as pd

def verify_lists(ids,old_ids,old_draws,seed):
    if ids!=old_ids:raise ValueError('Original cohort ordering differs; no samples will be redrawn')
    rows=[]
    for rep in range(1,11):
        expected=[ids[i] for i in draw_indices(len(ids),5000,seed,rep)]
        saved=old_draws(rep)
        if saved['rank'].tolist()!=list(range(1,5001)) or saved.s.tolist()!=expected:
            raise ValueError(f'Participant IDs differ from original replication {rep}')
        for n in [5000,1500,500]:rows.append(dict(replication=rep,n_reference=n,sample_sha256=p.digest(('\n'.join(expected[:n])+'\n').encode()),exact_original_ids=True))
    return rows

def main():
    x=json.loads((HERE/'extension.json').read_text());old=x['source_many_config'];cfg=Path(x['source_many_directory'])/'config.json'
    if hashlib.sha256(cfg.read_bytes()).hexdigest()!=x['source_many_config_sha256']:raise ValueError('Original configuration changed')
    cohort=p.Store(old['cohort_config']);source=p.Store(old['output_config'])
    pm=json.loads(cohort.get('participants_complete.json'))['traits']['ldl']
    sf=pd.read_csv(io.BytesIO(cohort.checked(pm['sample'])),sep='\t',dtype={'research_id':str})
    cohort.checked(pm['basis'])
    ids=sorted(sf.research_id.tolist())
    if len(ids)!=pm['n_samples'] or len(ids)!=len(set(ids)):raise ValueError('Invalid participant IDs')
    def draw(rep):return pd.read_csv(io.BytesIO(gzip.decompress(source.get(f'_samples/rep{rep:03d}.tsv.gz'))),sep='\t',dtype={'s':str})
    audit=verify_lists(ids,json.loads(source.get('_samples/canonical_ids.json')),draw,old['experiment']['master_seed'])
    dest=HERE/'reports';dest.mkdir(exist_ok=True)
    pd.DataFrame(audit).to_csv(dest/'original_draw_pairing.tsv',sep='\t',index=False)
    # Hashes only in this report; participant IDs remain in protected runtime caches.
    print(f'PASS: original frozen N={len(ids)} and all 30 nested participant lists match exactly.',flush=True)
if __name__=='__main__':main()
