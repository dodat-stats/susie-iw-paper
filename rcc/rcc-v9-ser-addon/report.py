"""LD-free summaries; merge with existing v9 metrics without refitting baselines."""
import argparse
import os
import zipfile
import numpy as np
import pandas as pd
from common import config, work, task_map, panels, hlabel, read, atomic_json, region_summary_dir, lock
from storage import TaskArchive, fit_key
from analysis import bootstrap_weights, performance


def collect():
    rows, sets = [], []
    for t in task_map():
        archive = TaskArchive(t['task'])
        for h in config()['simulation']['h2']:
            for panel in panels():
                for method in config()['methods']:
                    ids = {**t, 'h2':h, 'panel':panel, 'method':method}
                    key = fit_key(h, panel, method)
                    if not archive.has(key):
                        rows.append({**ids, 'status':'missing', 'scored':False})
                        continue
                    with archive.report_record(key) as root:
                        evaluation = read(root / 'evaluation.json')
                        row = evaluation['row']
                        if any(row[k] != v for k,v in ids.items()):
                            raise RuntimeError('Fit identity mismatch')
                        rows.append(row)
                        sets.extend({**ids, **{k:v for k,v in cs.items() if k!='variant_indices'}}
                                    for cs in evaluation['credible_sets'])
        if t['task'] % 20 == 0:
            print('Read small metrics through task',t['task'],flush=True)
    return pd.DataFrame(rows), pd.DataFrame(sets)


def matched(df, methods):
    key = ['task','h2','panel','method']
    if df.duplicated(key).any():raise ValueError('Duplicate fit identities')
    valid = df[df.scored.eq(True)].copy()
    if valid.empty:return valid
    expected = {(p,m) for p in panels() for m in methods}
    if not set(zip(valid.panel,valid.method)) <= expected:raise ValueError('Unexpected method/panel')
    sizes = valid.groupby(['task','h2']).size()
    keys = sizes[sizes.eq(len(expected))].reset_index()[['task','h2']]
    return valid.merge(keys,on=['task','h2'],validate='many_to_one')


def runtime(df, groups):
    rows = []
    for keys,g in df[df.status.ne('missing')].groupby(groups,dropna=False):
        if not isinstance(keys,tuple):keys=(keys,)
        seconds = pd.to_numeric(g.elapsed_seconds,errors='coerce').dropna()
        selected = pd.to_numeric(g.get('niter',pd.Series(index=g.index,dtype=float)),errors='coerce')
        total = selected.copy()
        for methods,field in [(['IW','IW100'],'total_iw_iterations'),(['RSparsePro'],'total_rsparsepro_iterations')]:
            if field in g:
                counts=pd.to_numeric(g[field],errors='coerce')
                use=g.method.isin(methods)&counts.notna()
                total.loc[use]=counts.loc[use]
        niter=total.dropna()
        fitted = g.status.isin(['converged','nonconverged'])
        rows.append({**dict(zip(groups,keys)), 'n_saved':len(g),'n_valid_fits':int(fitted.sum()),
            'n_converged':int(g.status.eq('converged').sum()),
            'n_nonconverged':int(g.status.eq('nonconverged').sum()),
            'nonconvergence_fraction_of_fitted':g.status.eq('nonconverged').sum()/fitted.sum() if fitted.any() else np.nan,
            'n_errors':int(g.status.eq('error').sum()),
            'total_seconds':seconds.sum(),'mean_seconds':seconds.mean(),'median_seconds':seconds.median(),
            'q25_seconds':seconds.quantile(.25),'q75_seconds':seconds.quantile(.75),'max_seconds':seconds.max(),
            'n_iteration_counts':len(niter),'n_missing_iteration_counts':int(total.isna().sum()),
            'iteration_scope':'sum across starts/training attempts when recorded; otherwise niter',
            'median_selected_iterations':selected.median(),
            'total_iterations':niter.sum() if len(niter) else np.nan,'mean_iterations':niter.mean(),
            'median_iterations':niter.median(),'q25_iterations':niter.quantile(.25),'q75_iterations':niter.quantile(.75),
            'p90_iterations':niter.quantile(.9),'max_iterations':niter.max()})
    return pd.DataFrame(rows)


def summarize(df, out, prefix, methods):
    cohort = matched(df, methods)
    cohort[['task','h2']].drop_duplicates().to_csv(out/(prefix+'matched_datasets.csv'),index=False)
    if cohort.empty:return cohort
    regions,weights = bootstrap_weights(cohort)
    for label,groups in [('pooled',['panel','method']),('by_h2',['h2','panel','method']),
                         ('by_L',['L_true','panel','method']),('by_L_h2',['L_true','h2','panel','method'])]:
        performance(cohort,groups,regions,weights).to_csv(out/(prefix+'performance_'+label+'.csv'),index=False)
    return cohort


def plot(df, out, methods, prefix=''):
    if df.empty:return
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    regions,weights=bootstrap_weights(df)
    agg=performance(df,['h2','panel','method'],regions,weights)
    colors={'RSS':'#D55E00','RSS_weak':'#E69F00','RSS_shrinkage':'#CC79A7','IW':'#0072B2',
            'IW100':'#009E73','RSparsePro':'#8C6BB1','SER':'#333333'}
    labels={'RSS':'SuSiE-RSS','RSS_weak':'RSS (λ=0.001)','RSS_shrinkage':'RSS (estimated λ)',
            'IW':'SuSiE-IW','IW100':'SuSiE-IW100','SER':'SER (L=1)'}
    order=panels();x=np.arange(len(order));ticks=['In-sample']+[p.split('_')[1] for p in order[1:]]
    fig,axes=plt.subplots(3,3,figsize=(12,9),layout='constrained')
    for j,h in enumerate(config()['simulation']['h2']):
        for i,(metric,title) in enumerate([('cs_coverage','Coverage'),('cs_power','Power'),('n_cs','Number of reported CSs')]):
            ax=axes[i,j]
            for method in methods:
                g=agg[agg.h2.eq(h)&agg.method.eq(method)&agg.metric.eq(metric)].set_index('panel').reindex(order)
                color=colors[method]
                ax.vlines(x,g.lower,g.upper,color=color,lw=.6,alpha=.6)
                marker='s' if method=='RSS' else '+' if method=='SER' else 'o'
                ax.plot(x,g.estimate,color=color,marker=marker,ms=3,lw=1.4,
                        mfc='white' if method in ('IW','IW100') else color,label=labels.get(method,method))
            if metric=='cs_coverage':ax.axhline(.95,color='gray',ls=':',lw=.8)
            ax.set_ylim(bottom=0,top=1.02 if metric!='n_cs' else None)
            ax.set_xticks(x,ticks,rotation=30);ax.set_ylabel(title);ax.spines[['top','right']].set_visible(False)
            if i==0:ax.set_title(f'h² = {100*h:g}%')
            if i==2:ax.set_xlabel('Reference sample size' if config()['experiment']=='reference_size' else 'Divergence time')
    handles,names=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,names,loc='outside lower center',ncol=4,fontsize=8)
    fig.suptitle(config()['experiment']+'; pooled counts, paired locus-bootstrap intervals')
    fig.savefig(out/(prefix+'performance.pdf'));fig.savefig(out/(prefix+'performance.png'),dpi=140);plt.close(fig)


def main():
    from source_data import source_root, validate_source
    p=argparse.ArgumentParser();p.add_argument('--experiment',choices=['reference_size','divergence']);p.add_argument('--no-plots',action='store_true');a=p.parse_args()
    if a.experiment:os.environ['RCC_EXPERIMENT']=a.experiment
    validate_source();c=config();out=work()/'report';out.mkdir(exist_ok=True)
    with lock(out/'report.lock'):
        df,sets=collect();df.to_csv(out/'fit_metrics.csv',index=False);sets.to_csv(out/'credible_sets.csv',index=False)
        cohort=summarize(df,out,'',c['methods'])
        for suffix,groups in [('by_method',['method']),('by_mismatch',['panel','method'])]:
            runtime(df,groups).to_csv(out/f'runtime_{suffix}.csv',index=False)
        cols=['task','region','draw','L_true','h2','panel','method','status','p','p_study',
              'n_causal_total','n_causal_available','n_causal_missing']
        df.reindex(columns=cols).to_csv(out/'snp_availability.csv',index=False)
        audit_cols=cols+['fallback_validation_method','fallback_validation_passed',
                         'fallback_validation_pip_max_abs','fallback_validation_sets_identical']
        audits=df.reindex(columns=audit_cols)
        audits=audits[audits.fallback_validation_method.notna()]
        audits.to_csv(out/'fallback_validation.csv',index=False)
        paths=[region_summary_dir(i)/'ld_diagnostics.csv' for i in range(1,c['simulation']['n_regions']+1)]
        paths=[p for p in paths if p.exists()]
        if paths:pd.concat([pd.read_csv(p) for p in paths]).to_csv(out/'ld_diagnostics.csv',index=False)
        identity=[]
        for region in range(1,c['simulation']['n_regions']+1):
            path=region_summary_dir(region)/'source_LD_verified.json'
            identity.append({'region':region,**(read(path) if path.exists() else {'exact_match':False})})
        pd.DataFrame(identity).to_csv(out/'dataset_identity.csv',index=False)
        # Existing v9 baselines are imported as immutable metrics, never rerun.
        parent=source_root()/'report'
        original=read(parent/'run_metadata.json')
        if original['specification']!=read(source_root()/'specification.json'):raise RuntimeError('Original report specification differs')
        baseline=pd.read_csv(parent/'fit_metrics.csv')
        source_methods=original['configuration']['methods']
        combined=pd.concat([baseline,df],ignore_index=True)
        combined.to_csv(out/'combined_fit_metrics.csv',index=False)
        all_methods=source_methods+c['methods']
        for suffix,groups in [('by_method',['method']),('by_mismatch',['panel','method'])]:
            runtime(combined,groups).to_csv(out/f'combined_runtime_{suffix}.csv',index=False)
        old_sets=parent/'credible_sets.csv'
        if old_sets.exists() and old_sets.stat().st_size>1:
            pd.concat([pd.read_csv(old_sets),sets],ignore_index=True).to_csv(out/'combined_credible_sets.csv',index=False)
        joint=summarize(combined,out,'combined_',all_methods)
        if not a.no_plots:
            plot(cohort,out,c['methods']);plot(joint,out,all_methods,'combined_')
        completion={'expected':len(df),'saved':int(df.status.ne('missing').sum()),
            'complete':bool(df.status.ne('missing').all()),'all_fits_valid':bool(df.scored.eq(True).all()),
            'matched_datasets':len(cohort[['task','h2']].drop_duplicates()),
            'combined_matched_datasets':len(joint[['task','h2']].drop_duplicates()),
            'by_status':{str(k):int(v) for k,v in df.status.value_counts().items()},
            'fallback_validation_n':len(audits),
            'fallback_validation_discrepancies':int(audits.fallback_validation_passed.eq(False).sum())}
        atomic_json(out/'completion.json',completion)
        atomic_json(out/'run_metadata.json',{'configuration':c,'completion':completion,'specification':read(work()/'specification.json'),
            'source':validate_source(),'power_denominator':'All original causal SNPs, including reference-unavailable SNPs',
            'coverage':'Pooled covered CS / reported CS; zero-set fits have no coverage denominator',
            'SER':'Native susieR 0.16.6 susie_ss; original RSS arguments with L=1, max_iter=100, tol=1e-4, no ridge; exact purity >= 0.5',
            'timing':'Model fitting plus CS construction; initial input loading, output, validation and LD generation excluded'})
        (out/'README.txt').write_text('v9 SER add-on. Native susieR 0.16.6 susie_ss with exactly the original baseline RSS arguments except L=1. max_iter=100, absolute ELBO tolerance=1e-4; fixed residual variance=1; prior variance estimated by optim; no ridge. 95% CSs, exact minimum absolute correlation >=0.5. Zero-CS fits contribute zero sets/power and no coverage denominator. Valid nonconverged fits are scored. Primary curves use complete paired trajectories across panels and methods; missing/errors are reported separately. Power counts distinct captured causal SNPs with all original causal SNPs as denominator. Original v9 baselines are imported, not refitted. No LD matrices in this export.\n')
        temp=work()/'report.zip.partial'
        with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(out.iterdir()):
                if p.is_file() and p.suffix!='.lock':z.write(p,'report/'+p.name)
        temp.replace(work()/'report.zip');print(completion)


if __name__=='__main__':main()
