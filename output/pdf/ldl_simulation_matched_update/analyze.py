from pathlib import Path
import json,hashlib,zipfile
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
BASE=ROOT/'AoU-results/LDL';DATA=BASE/'simulation-matched'
methods=['RSS','IW','RSparsePro'];conditions=['in_sample','5000','1500','500']
all_rows=[];audit=[];checks={};sources={}
for name,B,expected in [('ldl19_sim_matched',10,1767),('ldl_apoe30_sim_matched',30,273),('ldl_apob30_sim_matched',30,273)]:
 for label in ['summary','plot_data']:
  arc=BASE/(name+'_'+label+'.zip');sources[str(arc.relative_to(ROOT))]=hashlib.sha256(arc.read_bytes()).hexdigest()
 summary=DATA/(name+'_summary');plots=DATA/(name+'_plot_data')
 fs=pd.read_csv(summary/'fit_summary.tsv',sep='\t');other=pd.read_csv(plots/'fit_summary.tsv',sep='\t')
 pd.testing.assert_frame_equal(fs,other);assert len(fs)==expected
 assert not fs.duplicated(['locus','replication','n_reference','method']).any()
 assert fs.status.isin(['converged','nonconverged']).all() and (fs.score_convention=='sqrt(N)*v').all()
 assert fs.N.eq(121469).all()
 checks[name]={'fits':len(fs),'converged':int(fs.status.eq('converged').sum()),'nonconverged':fs.loc[fs.status.ne('converged'),['locus','method','replication','n_reference','niter']].to_dict('records')}
 silver=pd.read_csv(summary/'silver_metrics.tsv',sep='\t');st=pd.read_csv(summary/'stability.tsv',sep='\t')
 for locus,lf in fs.groupby('locus',sort=False):
  folder=plots/'plot_data'/locus;meta=json.loads((folder/'metadata.json').read_text())
  v=pd.read_csv(folder/'variants.tsv',sep='\t');pips=pd.read_csv(folder/'pips.tsv.gz',sep='\t');cs=pd.read_csv(folder/'credible_sets.tsv.gz',sep='\t')
  assert pips.variant_id.tolist()==v.variant_id.tolist() and len(v)==meta['p']
  assert len(lf)==3*(1+3*B)
  assert set(lf[lf.replication>0].replication)==set(range(1,B+1))
  A=pd.read_csv(folder/'silver_alpha.tsv.gz',sep='\t').iloc[:,1:].to_numpy(float)
  assert A.shape==(meta['L_star'],len(v));assert np.allclose(A.sum(axis=1),1)
  basepip=1-np.prod(1-A,axis=0) # Retained effects only; do not equate to full-model PIP.
  for r in lf.itertuples():
   C=cs[(cs.replication==r.replication)&(cs.n_reference==r.n_reference)&(cs.method==r.method)]
   G=[g.study_variant_index.to_numpy(int) for _,g in C.groupby('CS')]
   assert len(G)==r.n_cs and C.variant_id.tolist()==v.variant_id.iloc[C.study_variant_index].tolist()
   col=f'rep{r.replication:03d}_n{0 if r.replication==0 else r.n_reference}_{r.method}'
   P=pips[col].to_numpy(float);assert np.isfinite(P).sum()==r.p_retained
   assert ((P[np.isfinite(P)]>=0)&(P[np.isfinite(P)]<=1)).all()
   np.testing.assert_allclose(C.PIP,P[C.study_variant_index],rtol=1e-12,atol=1e-14)
   if r.replication:
    masks=[np.isfinite(pips[f'rep{r.replication:03d}_n{r.n_reference}_{m}']) for m in methods]
    assert all(np.array_equal(masks[0],m) for m in masks)
   cov=sum(1-np.prod(1-A[:,g].sum(axis=1)) for g in G)
   union=np.unique(np.concatenate(G)) if G else np.array([],int)
   power=A[:,union].sum();L=len(A)
   if L:
    z=silver[(silver.locus==locus)&(silver.replication==r.replication)&(silver.n_reference==r.n_reference)&(silver.method==r.method)]
    assert len(z)==1
    np.testing.assert_allclose([cov,power],z[['coverage_numerator','power_numerator']].iloc[0],rtol=1e-10,atol=1e-11)
   if name=='ldl19_sim_matched':all_rows.append(dict(locus=locus,method=r.method,condition='in_sample' if r.replication==0 else str(r.n_reference),replication=r.replication,baseline_n_cs=L,coverage_numerator=cov,coverage_denominator=len(G),recovery_numerator=power,recovery_denominator=L,cs_size_sum=len(C),n_cs=len(G),coverage=cov/len(G) if len(G) else np.nan,signal_recovery=power/L if L else np.nan))
  common=np.isfinite(pips.iloc[:,1:]).all(axis=1).to_numpy();assert common.sum()==meta['p_common']
  for n in [5000,1500,500]:
   for m in methods:
    M=np.column_stack([pips[f'rep{b:03d}_n{n}_{m}'][common] for b in range(1,B+1)])
    ss=st[(st.locus==locus)&(st.n_reference==n)&(st.method==m)].sort_values('replication')
    if len(ss):
     assert len(ss)==B and (ss.variance_denominator==B-1).all()
     np.testing.assert_allclose(ss.variance_sum,np.var(M,axis=1,ddof=1).sum(),rtol=1e-9,atol=1e-12)
     np.testing.assert_allclose(ss.rmse_rss,np.sqrt(((M-pips.rep000_n0_RSS[common].to_numpy()[:,None])**2).mean(axis=0)),rtol=1e-9,atol=1e-12)
  if name=='ldl19_sim_matched':audit.append(dict(locus=locus,n_snps=len(v),n_reference_effects=len(A),group='single' if len(A)==1 else 'multiple' if len(A)>1 else 'no_reference_signal',alpha_sum_error=max(abs(A.sum(axis=1)-1),default=0)))
  else:
   st[st.locus==locus].groupby(['n_reference','method']).agg(mean_cs=('variance_denominator','size')) # summarized with CS counts below
   means=lf[lf.replication>0].groupby(['n_reference','method']).agg(mean_cs=('n_cs','mean'),sd_cs=('n_cs','std'),fallback=('fallback','sum'),mean_eta0=('eta0','mean'),mean_lambda=('lambda','mean'))
   means=means.join(st.groupby(['n_reference','method'])[['p_common','rmse_rss','variance_sum']].mean())
   means.to_csv(OUT/(locus+'_summary.tsv'),sep='\t')
   lf[lf.replication==0].to_csv(OUT/(locus+'_baselines.tsv'),sep='\t',index=False)
old=pd.read_csv(OUT/'before/output/pdf/ldl_silver_standard/per_fit_metrics.tsv',sep='\t')
x=pd.concat([pd.DataFrame(all_rows),old[old.locus=='HLA_LDL']],ignore_index=True)
assert len(x)==1860 and not x.duplicated(['locus','method','condition','replication']).any()
x.to_csv(OUT/'per_fit_metrics.tsv',sep='\t',index=False)
olda=pd.read_csv(OUT/'before/output/pdf/ldl_silver_standard/reference_audit.tsv',sep='\t')
a=pd.concat([pd.DataFrame(audit),olda[olda.locus=='HLA_LDL']],ignore_index=True)
a.to_csv(OUT/'reference_audit.tsv',sep='\t',index=False)
# Keep the existing table layout/order and replace only the requested locus rows.
table=(OUT/'before/tex/tables/LDL_supplementary_CS_table.tex').read_text();rows=[]
for locus in a.locus:
 label='9p21' if locus=='CHR9P21_LDL' else r'\textit{'+locus.removesuffix('_LDL').replace('_','-')+'}'
 vals=[];record={'locus':locus}
 for cond in conditions:
  for m in methods:
   z=x[(x.locus==locus)&(x.condition==cond)&(x.method==m)]
   assert len(z)==(1 if cond=='in_sample' else 10)
   mean=z.n_cs.mean();record[cond+'_'+m]=mean
   vals.append(str(int(mean)) if cond=='in_sample' else f'{mean:.1f}'+(r'$^{*}$' if (z.n_cs==10).any() else ''))
 line=label+' & '+' & '.join(vals)+r' \\'
 oldline=next(l for l in table.splitlines() if l.startswith(label+' &'))
 if locus=='HLA_LDL':assert line==oldline
 else:table=table.replace(oldline,line)
 rows.append(record)
table=table.replace('% Generated by susieRobust-main/AoU-30-loci/48_ldl_silver_reference/make_SI_table.py.','% Updated by output/pdf/ldl_simulation_matched_update/analyze.py.')
(ROOT/'tex/tables/LDL_supplementary_CS_table.tex').write_text(table)
(OUT/'LDL_supplementary_CS_table.tex').write_text(table)
pd.DataFrame(rows).to_csv(OUT/'LDL_supplementary_CS_table.tsv',sep='\t',index=False)
(OUT/'audit.json').write_text(json.dumps({'sources':sources,'runs':checks,'coverage_power_recomputed':True,'PIP_alignment_and_variance_verified':True},indent=2)+'\n')
print(json.dumps(checks,indent=2));print(a.groupby('group').size())
