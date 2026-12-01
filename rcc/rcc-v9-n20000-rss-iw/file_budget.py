import json
from common import config

def budget():
    c=config();s=c['simulation'];loci=len(c['experiments'])*s['n_regions'];tasks=loci*s['n_draws']*len(s['L_true'])
    counts={'task_pack_index_lock_triplets':3*tasks,'small_locus_summaries_markers_locks':14*loci,'one_log_per_locus_and_report':loci+len(c['experiments']),'report_allowance':220,'specification_and_submission_allowance':30}
    return {'loci':loci,'task_archives':tasks,'method_fits':s['n_regions']*s['n_draws']*len(s['L_true'])*len(s['h2'])*len(c['methods'])*sum(1+len(s['reference_sizes'] if exp=='reference_size' else s['divergence_times']) for exp in c['experiments']),'max_concurrent_locus_jobs':c['execution']['locus']['concurrency'],'effective_max_concurrent_locus_jobs':min(c['execution']['locus']['concurrency'],s['n_regions']),'persistent_files':counts,'estimated_total_files':sum(counts.values()),'persistent_LD_matrix_files':0,'persistent_eigendecomposition_files':0,'notes':'Excludes installed software and repeated submission logs. Per-fit files exist only inside compact archive records or node-local scratch. In-sample is fitted once per dataset/method.'}
if __name__=='__main__':print(json.dumps(budget(),indent=2))
