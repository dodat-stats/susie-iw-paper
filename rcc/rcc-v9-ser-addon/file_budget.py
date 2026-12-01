"""Predict shared-storage files; per-fit files exist only inside compact packs."""
import json
from common import config, attempts_per_task

def budget():
    c=config();s=c['simulation'];loci=len(c['experiments'])*s['n_regions']
    tasks=loci*s['n_draws']*len(s['L_true'])
    items={'task_pack_index_lock_triplets':tasks*3,'small_locus_records':loci*16,
           'merged_Slurm_logs':loci+len(c['experiments']),
           'reports_and_export_allowance':200,'submission_metadata':10}
    return {'loci':loci,'task_archives':tasks,'method_attempts':tasks*attempts_per_task(),
            'concurrency':c['execution']['locus']['concurrency'],
            'persistent_files':items,'estimated_total_files':sum(items.values()),
            'persistent_LD_matrix_files':0,'persistent_eigendecomposition_files':0,
            'notes':'About 4,900 new experiment files, excluding bundled source and repeated submission logs. Original v9 environment reused. Dense LD/genotypes and individual fit files live only in node-local scratch; summaries and posterior records live inside task packs.'}
if __name__=='__main__':print(json.dumps(budget(),indent=2))
