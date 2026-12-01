"""Evaluate at checkpoint time; report from small archived records without LD."""
import argparse,json,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from common import config,work,task_map,panels,hlabel,read,atomic_json,region_summary_dir,lock

COLORS={'RSS_weak':'#E69F00','RSS_shrinkage':'#CC79A7','RSS':'#D55E00','IW':'#0072B2','IW100':'#009E73','RSparsePro':'#8C6BB1'}
LABELS={'RSS_weak':'RSS (λ=0.001)','RSS_shrinkage':'RSS (estimated λ)','RSS':'SuSiE-RSS','IW':'SuSiE-IW','IW100':'SuSiE-IW100','RSparsePro':'RSparsePro'}
def read_table(path):
    with path.open('r') as f:return pd.read_csv(f,sep='\t')

def evaluate_saved(out,tr,R,full_truth=None):
    row=read(out/'summary.json');row['n_cs_native']=row.get('n_cs');row['scored']=row['status'] in ('converged','nonconverged','qc_filtered')
    row['report_policy']='valid_fits_including_nonconverged; native_RSparsePro_sets; SuSiE_exact_purity_0.5; full_causal_denominator'
    if full_truth is None:full_truth=tr
    study_ids=tr.study_variant_index.to_numpy(dtype=int) if 'study_variant_index' in tr else tr.variant_index.to_numpy(dtype=int)
    truth=set(full_truth.loc[full_truth.causal==1,'variant_index'].astype(int))
    available=set(study_ids);missing=truth-available
    if not truth:raise ValueError('No simulated causal SNPs in full truth')
    if 'L_true' in row and len(truth)!=row['L_true']:raise ValueError('Full causal denominator differs from L_true')
    if len(study_ids)!=len(R) or len(available)!=len(R):raise ValueError('Panel SNP map dimension/duplicates')
    row.update(p_study=len(full_truth),n_causal_total=len(truth),n_causal_available=len(truth&available),
        n_causal_missing=len(missing),missing_causal_indices=sorted(missing),
        causal_availability_ceiling=len(truth&available)/len(truth))
    if not row['scored']:return row,None,[]
    pp=read_table(out/'pip.tsv');saved=read(out/'credible_sets.json');sets=saved['sets']
    if not np.array_equal(pp.variant_index,tr.variant_index):raise ValueError('PIP ordering mismatch')
    if 'study_variant_index' in pp and not np.array_equal(pp.study_variant_index,study_ids):raise ValueError('PIP study index mismatch')
    pip=pp.pip.to_numpy();details=[]
    if not np.isfinite(pip).all() or np.any((pip<0)|(pip>1)):raise ValueError('Invalid PIP')
    kept=[]
    for i,cs in enumerate(sets,1):
        if not cs or len(set(cs))!=len(cs) or any(not isinstance(j,int) or j<0 or j>=len(R) for j in cs):raise ValueError('Invalid CS')
        original=study_ids[cs].tolist()
        if 'study_sets' in saved and original!=saved['study_sets'][i-1]:raise ValueError('CS study index mismatch')
        purity=min([1.]+[float(np.abs(R[np.ix_(cs[k:k+256],cs)]).min()) for k in range(0,len(cs),256)])
        retain=row['method']=='RSparsePro' or purity>=config()['fitting']['min_abs_corr']
        if retain:kept.append(original)
        hits=set(original)&truth
        details.append(dict(native_cs_index=i,size=len(cs),purity=purity,retained=retain,contains_causal=bool(hits),causal_count=len(hits),causal_indices=sorted(hits),variant_indices=original))
    union=set().union(*(set(x) for x in kept)) if kept else set()
    captured=len(union&truth);covered=sum(bool(set(x)&truth) for x in kept);ncs=len(kept)
    row.update(n_cs=ncs,covered_cs=covered,covered_causal=captured,cs_coverage=covered/ncs if ncs else None,
      cs_power=captured/len(truth),cs_power_available=captured/len(truth&available) if truth&available else None,
      purity_removed_cs=len(sets)-ncs,mean_cs_size=float(np.mean([len(x) for x in kept])) if ncs else None)
    return row,pip,details
