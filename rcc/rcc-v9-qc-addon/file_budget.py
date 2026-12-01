import json
from common import config,BASE

def budget():
    c=config();s=c['simulation'];tasks=len(c['experiments'])*s['n_regions']*s['n_draws']*len(s['L_true'])
    items={'task_pack_index_lock_triplets':tasks*3,'small_locus_records':60*16,
           'merged_Slurm_logs':62,'reports_and_export_allowance':100,'submission_metadata':10}
    return {'loci':60,'task_archives':tasks,'method_attempts':43200,'concurrency':32,
            'persistent_files':items,'estimated_total_files':sum(items.values()),
            'persistent_LD_matrix_files':0,'persistent_eigendecomposition_files':0,
            'notes':'About 4,800 new experiment files, excluding bundled source and repeated submission logs. Existing v9 environment reused. All dense LD/genotypes and per-fit work live only in node-local scratch.'}
if __name__=='__main__':print(json.dumps(budget(),indent=2))
