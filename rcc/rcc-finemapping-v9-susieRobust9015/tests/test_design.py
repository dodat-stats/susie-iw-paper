import os,sys,json,hashlib
from pathlib import Path
BASE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(BASE))
from common import config,task_map,panels,attempts_per_task,region_spec,seed
from file_budget import budget
seeds=[];total=0
for experiment in ['reference_size','divergence']:
 os.environ['RCC_EXPERIMENT']=experiment;c=config();s=c['simulation']
 assert s['n_regions']==30 and s['sequence_lengths']==[1000000,1500000,2000000]
 assert s['n_loci_per_length']==10 and s['n_draws']==5 and s['L_true']==[1,2,3,5] and s['h2']==[.001,.005,.01]
 assert s['reference_sizes']==[5000,2500,1000,500,250] and s['divergence_times']==[1,100,150,200,250]
 assert s['independent_h2_draws'] and s['causal_configuration']=='independent_per_locus_L_h2_and_draw'
 assert s['variant_selection']=='study_MAF_then_panel_specific_nonzero_genotype_variance'
 assert not s['resample_after_reference_filtering'] and not s['rescale_effects_after_reference_filtering']
 assert len(task_map())==600 and len(panels())==6 and len(c['methods'])==6
 n=len(task_map())*attempts_per_task();assert n==64800;total+=n
 for length in s['sequence_lengths']:assert sum(region_spec(i)['sequence_length']==length for i in range(1,31))==10
 seeds.append(seed('region/1/ancestry'))
 f=c['fitting'];assert f['susieR_version']=='0.16.6' and f['eta0_initializations']==[100,1000,5000,10000]
 assert f['iw_max_iter']==200 and f['iw_tol']==1e-4 and f['rss_max_iter']==100 and f['rss_tol']==1e-4
 assert f['reference_rss_ridge']==0 and f['rss_fixed_lambda']==.001
 assert c['execution']['locus']['concurrency']==32
assert seeds[0]!=seeds[1] and total==129600
assert budget()['estimated_total_files']<5000 and budget()['persistent_LD_matrix_files']==0
assert budget()['method_fits']==129600 and budget()['max_concurrent_locus_jobs']==32 and budget()['effective_max_concurrent_locus_jobs']==30
contract=json.loads((BASE/'validation/ld_seed_contract.json').read_text())
for name,digest in contract['unchanged_demography_sha256'].items():
 assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==digest
for exp in ['reference_size','divergence']:
 os.environ['RCC_EXPERIMENT']=exp
 for region in range(1,31):
  for key in [f'region/{region}/ancestry',f'region/{region}/mutations',f'region/{region}/split']:
   expected=int.from_bytes(hashlib.sha256(f'20261103:{exp}:{key}'.encode()).digest()[:8],'little')%2147483646+1
   assert seed(key)==expected
print('PASS: 60 loci, 129,600 fits, new filtering/grids, RSS=100/IW=200, unchanged demographic code and seed namespaces, <5,000 experiment files.')
