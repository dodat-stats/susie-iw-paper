import json
from common import config, task_map, attempts_per_task

def budget():
    c=config();s=c['simulation'];loci=len(c['experiments'])*s['n_regions'];tasks=len(task_map())
    counts={'task_pack_index_lock_triplets':3*tasks,'small_locus_summaries_markers_locks':14*loci,'one_log_per_locus_and_report':loci+2,'report_allowance':220,'specification_and_submission_allowance':30}
    return {'loci':loci,'task_archives':tasks,'method_fits':sum(attempts_per_task(t) for t in task_map()),'max_concurrent_locus_jobs':c['execution']['locus']['concurrency'],'effective_max_concurrent_locus_jobs':min(c['execution']['locus']['concurrency'],s['n_regions']),'persistent_files':counts,'estimated_total_files':sum(counts.values()),'persistent_LD_matrix_files':0,'persistent_eigendecomposition_files':0,'notes':'Excludes installed software and repeated submission logs. Per-fit files exist only inside compact archive records or node-local scratch. In-sample is fitted once per dataset/method.'}
if __name__=='__main__':print(json.dumps(budget(),indent=2))
