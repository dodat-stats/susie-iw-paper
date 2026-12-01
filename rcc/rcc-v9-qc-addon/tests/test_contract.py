import sys,hashlib,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import BASE,config,read,sha,seed,association_seeds,task_map,panels,attempts_per_task
from file_budget import budget

for exp in ['reference_size','divergence']:
    os.environ['RCC_EXPERIMENT']=exp;c=config()
    saved=read(BASE/'provenance'/f'v9_{exp}_specification.json')
    for key in ['seed','simulation','fitting','experiments']:
        assert c[key]==saved['configuration'][key],key
    for name in ['generate.py','snp_filtering.py','reference_demography.py','divergence_demography.py','requirements.txt']:
        assert sha(BASE/name)==saved['files'][name]
    assert sha(BASE/'v9_fit.R')==saved['files']['fit.R']
    tasks=task_map();assert len(tasks)==600 and len(panels())==6
    assert len(tasks)*attempts_per_task()==21600
    for t in tasks:
        for h in c['simulation']['h2']:
            prefix=f"region/{t['region']}/L/{t['L_true']}/h2/{h:.10g}/draw/{t['draw']}"
            expected=tuple(int.from_bytes(hashlib.sha256(f"20261103:{exp}:{prefix}/{kind}".encode()).digest()[:8],'little')%2147483646+1 for kind in ['architecture','noise'])
            assert association_seeds(t,h)==expected
    assert c['qc']['slalom_mode']=='variant_filter_with_separate_locus_flag'
    assert c['storage']['ld_retention']=='node_local_only'
    assert c['fitting']['rss_max_iter']==100 and c['fitting']['rss_tol']==1e-4 and c['fitting']['reference_rss_ridge']==0
q=read(BASE/'packages/qc/provenance.json')
for name,digest in q['sha256'].items():assert sha(BASE/'packages/qc'/name)==digest,name
assert budget()['estimated_total_files']<5000
print('PASS: both original v9 simulation contracts, generator/RSS hashes, 3,600 architecture/noise seed pairs, 43,200 attempts, pinned QC sources, no LD retention, <5,000 result files.')
