"""Prespecified pooled summaries on complete method/LD trajectories."""
import numpy as np
import pandas as pd
from common import config, panels, task_spec

KEY=['task','h2','panel','method']

def matched_cohort(df):
    if df.duplicated(KEY).any():raise ValueError('Duplicate fit identities')
    valid=df[df.scored.eq(True)].copy()
    if valid.empty:return valid,pd.DataFrame(columns=['task','h2'])
    for name in ['n_cs','covered_cs','covered_causal','L_true']:
        if not np.isfinite(valid[name]).all():raise ValueError('Invalid performance counts')
    assert valid.covered_cs.le(valid.n_cs).all() and valid.covered_causal.le(valid.L_true).all()
    keys=[]
    for (task,h),g in valid.groupby(['task','h2']):
        expected={(p,m) for p in panels(task_spec(int(task))) for m in config()['methods']}
        actual=set(zip(g.panel,g.method))
        if not actual<=expected: raise ValueError('Unexpected panel/method')
        if actual==expected: keys.append({'task':task,'h2':h})
    keys=pd.DataFrame(keys,columns=['task','h2'])
    return valid.merge(keys,on=['task','h2'],validate='many_to_one'),keys


def bootstrap_weights(df):
    regions=np.sort(df.region.unique());lookup={r:i for i,r in enumerate(regions)}
    c=config();B=c['reporting']['bootstrap_replicates']
    rng=np.random.default_rng(c['reporting']['bootstrap_seed']+c['experiments'].index(c['experiment']))
    weights=np.zeros((B,len(regions)),dtype=np.int16)
    loci=df[['region','length_mb']].drop_duplicates()
    assert not loci.region.duplicated().any()
    for _,g in loci.groupby('length_mb'):
        positions=np.array([lookup[r] for r in sorted(g.region)])
        weights[:,positions]=rng.multinomial(len(positions),np.full(len(positions),1/len(positions)),size=B)
    return regions,weights


def ratio(g,num_col,den_col,regions,weights,metric,constant_den=False):
    tmp=g.assign(_num=g[num_col],_den=1 if constant_den else g[den_col])
    sums=tmp.groupby('region')[['_num','_den']].sum().reindex(regions,fill_value=0)
    num=sums._num.to_numpy();den=sums._den.to_numpy()
    bn=np.sum(weights*num[None,:],axis=1);bd=np.sum(weights*den[None,:],axis=1)
    draws=np.divide(bn,bd,out=np.full(len(bn),np.nan),where=bd>0)
    finite=draws[np.isfinite(draws)]
    lo,hi=np.quantile(finite,[.025,.975]) if len(finite) else (np.nan,np.nan)
    return dict(metric=metric,estimate=num.sum()/den.sum() if den.sum()>0 else np.nan,
                lower=lo,upper=hi,numerator=float(num.sum()),denominator=float(den.sum()),
                n_fits=len(g),n_loci=g.region.nunique(),n_valid_bootstrap=len(finite))


def performance(df,groups,regions,weights):
    rows=[]
    for keys,g in df.groupby(groups,dropna=False):
        if not isinstance(keys,tuple):keys=(keys,)
        for metric,numerator,denominator,constant in [
            ('cs_coverage','covered_cs','n_cs',False),
            ('cs_power','covered_causal','L_true',False),
            *([('cs_power_available','covered_causal','n_causal_available',False)] if 'n_causal_available' in g else []),
            ('n_cs','n_cs','n_cs',True)]:
            rows.append({**dict(zip(groups,keys)),**ratio(g,numerator,denominator,regions,weights,metric,constant)})
    return pd.DataFrame(rows)


def diagnostics(df,regions,weights):
    rows=[]
    for (panel,method),g in df.groupby(['panel','method']):
        g=g.assign(nonconverged=g.status.isin(['nonconverged','budget_exhausted','stopping_unknown']).astype(int))
        for metric,col in [('runtime_seconds','elapsed_seconds'),('nonconvergence_rate','nonconverged')]:
            if not np.isfinite(g[col]).all():raise ValueError('Missing timing/status in scored fit')
            rows.append(dict(panel=panel,method=method,**ratio(g,col,col,regions,weights,metric,True)))
        if method=='IW':
            subset=g[g.L_true.isin(config()['reporting']['fallback_L_true'])].copy()
            if subset.empty:continue
            assert subset.fallback_single_effect.notna().all()
            assert subset.fallback_single_effect.isin([True,False]).all()
            subset['fallback']=subset.fallback_single_effect.astype(int)
            rows.append(dict(panel=panel,method=method,**ratio(subset,'fallback','fallback',regions,weights,'fallback_rate',True)))
    return pd.DataFrame(rows)
