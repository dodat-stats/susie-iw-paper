"""Audit the confirmed study-size experiment and its v9 reconstruction contract."""
import os,sys,json,hashlib
from pathlib import Path
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE))
from common import config,task_map,panels,attempts_per_task,region_spec,seed
from file_budget import budget
os.environ['RCC_EXPERIMENT']='reference_size'
c=config();s=c['simulation'];f=c['fitting']
assert c['experiments']==['reference_size'] and c['methods']==['RSS','IW']
assert s['n_regions']==30 and s['sequence_lengths']==[1000000,1500000,2000000]
assert s['n_loci_per_length']==10 and s['n_draws']==5 and s['L_true']==[1,2,3,5] and s['h2']==[.01]
assert (s['n_gwas'],s['n_reference'],s['n_individuals'])==(20000,5000,25000)
assert s['reference_sizes']==[5000,2500,1000,500,250] and s['divergence_times']==[]
assert s['independent_h2_draws'] and s['causal_configuration']=='independent_per_locus_L_h2_and_draw'
assert s['variant_selection']=='study_MAF_then_panel_specific_nonzero_genotype_variance'
assert not s['resample_after_reference_filtering'] and not s['rescale_effects_after_reference_filtering']
assert s['recombination_rate']==1e-8 and s['mutation_rate']==2.36e-8
assert s['dtwf_generations']==100 and s['maf_min']==.01 and not s['retain_tree_sequence']
assert len(task_map())==600 and len(panels())==6 and attempts_per_task()==12
for length in s['sequence_lengths']:
    assert sum(region_spec(i)['sequence_length']==length for i in range(1,31))==10
assert f['susieR_version']=='0.16.6' and f['susieRobust_version']=='0.0.0.9015'
assert f['eta0_initializations']==[100,1000,5000,10000]
assert f['iw_max_iter']==200 and f['iw_tol']==1e-4 and f['rss_max_iter']==100 and f['rss_tol']==1e-4
assert f['reference_rss_ridge']==0 and f['L_max']==10
assert c['execution']['locus']['concurrency']==32
b=budget()
assert b['method_fits']==7200 and b['task_archives']==600 and b['estimated_total_files']<2600
assert b['persistent_LD_matrix_files']==b['persistent_eigendecomposition_files']==0
assert b['max_concurrent_locus_jobs']==32 and b['effective_max_concurrent_locus_jobs']==30
contract=json.loads((BASE/'validation/ld_seed_contract.json').read_text())
for name,digest in contract['unchanged_demography_sha256'].items():
    assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==digest
for region in range(1,31):
    for key in [f'region/{region}/ancestry',f'region/{region}/mutations',f'region/{region}/split']:
        expected=int.from_bytes(hashlib.sha256(f'20261103:reference_size:{key}'.encode()).digest()[:8],'little')%2147483646+1
        assert seed(key)==expected
from generate import generate_region
os.environ.pop('RCC_REGION_SCRATCH',None)
try:generate_region(1)
except RuntimeError as e:assert 'node-local scratch' in str(e)
else:raise AssertionError('Generation without scratch was accepted')
print('PASS: N=20,000; 30 loci; 600 association datasets; 7,200 fits; reference only; 32-job cap (30 loci); about 2,500 files; no retained LD.')
