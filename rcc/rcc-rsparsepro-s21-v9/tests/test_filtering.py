"""Panel-specific SNP loss must preserve full truth, v, identity, and denominators."""
import sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np,pandas as pd,tskit
from snp_filtering import select_study_genotypes,panel_indices,subset_truth,variable_columns
from report import evaluate_saved
from common import atomic_json
# One study-common SNP is absent in panel B; another is below study MAF.
t=tskit.TableCollection(sequence_length=10)
for i in range(12):t.nodes.add_row(flags=tskit.NODE_IS_SAMPLE,time=0)
clade=t.nodes.add_row(time=1);root=t.nodes.add_row(time=2)
for i in range(12):t.edges.add_row(0,10,clade if i in [0,1,4,5] else root,i)
t.edges.add_row(0,10,root,clade)
for pos,node in [(1,clade),(2,0),(3,root)]:
 site=t.sites.add_row(pos,ancestral_state='A');t.mutations.add_row(site,node,derived_state='T')
t.sort();ts=t.tree_sequence()
groups={'study':np.arange(4).reshape(2,2),'A':np.arange(4,8).reshape(2,2),'B':np.arange(8,12).reshape(2,2)}
G,variants,audit=select_study_genotypes(ts,groups,.3)
assert variants.position.tolist()==[1.] and audit['n_study_snps']==1
maps=panel_indices(G)
assert maps['in_sample'].tolist()==[0] and maps['A'].tolist()==[0] and maps['B'].tolist()==[]
assert not variable_columns(np.array([[1,0,2],[1,0,2]])).any()
# Remove a causal SNP, preserving its marginal contribution at retained SNPs.
R=.7**abs(np.arange(4)[:,None]-np.arange(4));b=np.array([0.,.1,.2,0.]);v=R@b
full=pd.DataFrame(dict(variant_index=np.arange(4),causal=[0,1,1,0],beta=b,v=v,Z=np.sqrt(200000)*v))
ids=np.array([0,1,3]);tr=subset_truth(full,ids)
np.testing.assert_array_equal(tr.v,full.v.iloc[ids]);np.testing.assert_array_equal(tr.beta,full.beta.iloc[ids])
assert not np.allclose(tr.v,R[np.ix_(ids,ids)]@b[ids])
assert tr.study_variant_index.tolist()==[0,1,3]
with tempfile.TemporaryDirectory() as tmp:
 d=Path(tmp);purity_R=np.full((3,3),.9);np.fill_diagonal(purity_R,1)
 pd.DataFrame(dict(variant_index=range(3),study_variant_index=ids,pip=[.3,.9,.2])).to_csv(d/'pip.tsv',sep='\t',index=False)
 atomic_json(d/'credible_sets.json',{'sets':[[1],[0,1],[2]],'study_sets':[[1],[0,1],[3]]})
 for method in ['RSS','IW','RSparsePro','RSparsePro relaxed']:
  atomic_json(d/'summary.json',dict(method=method,status='nonconverged',n_cs=3,L_true=2))
  row,pip,sets=evaluate_saved(d,tr,purity_R,full)
  assert row['scored'] and row['cs_coverage']==2/3 and row['cs_power']==.5 and row['cs_power_available']==1
  assert row['covered_causal']==1 and row['n_causal_missing']==1 and row['missing_causal_indices']==[2]
  assert row['causal_availability_ceiling']==.5 and sets[2]['variant_indices']==[3]
  lower_purity=purity_R.copy();lower_purity[0,1]=lower_purity[1,0]=.4
  filtered,_,_=evaluate_saved(d,tr,lower_purity,full)
  assert filtered['n_cs']==(3 if method.startswith('RSparsePro') else 2)
 all_missing=full.copy();all_missing['causal']=[0,0,1,0]
 atomic_json(d/'summary.json',dict(method='RSS',status='converged',n_cs=3,L_true=1))
 row,_,_=evaluate_saved(d,tr,purity_R,all_missing)
 assert row['cs_power']==0 and row['cs_power_available'] is None and row['n_causal_available']==0
print('PASS: study-only ascertainment, panel monomorphism, non-contiguous mapping, unchanged v/effects, original-causal denominator, duplicate hits, all-causals-missing case.')
