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
    row=read(out/'summary.json');row['n_cs_native']=row.get('n_cs');row['scored']=row['status'] in ('converged','nonconverged')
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

def collect():
    from storage import TaskArchive,fit_key
    rows=[];sets=[];starts=[]
    for t in task_map():
        a=TaskArchive(t['task'])
        for h in config()['simulation']['h2']:
            for panel in panels():
                for method in config()['methods']:
                    ids={**t,'h2':h,'panel':panel,'method':method};key=fit_key(h,panel,method)
                    if not a.has(key):rows.append({**ids,'status':'missing','scored':False});continue
                    with a.report_record(key) as root:
                        e=read(root/'evaluation.json');row=e['row']
                        if any(row[k]!=v for k,v in ids.items()):raise RuntimeError('Report identity mismatch')
                        rows.append(row)
                        sets.extend({**ids,**{k:v for k,v in x.items() if k!='variant_indices'}} for x in e['credible_sets'])
                        if method in ('IW','IW100') and (root/'initialization_history.tsv').exists():
                            hist=read_table(root/'initialization_history.tsv')
                            starts.extend({**ids,**r} for r in hist.to_dict('records'))
        if t['task']%20==0:print('Read compact indexes/metrics through task',t['task'],flush=True)
    set_columns=list(task_map()[0])+['h2','panel','method','native_cs_index','size','purity','retained','contains_causal','causal_count','causal_indices']
    return pd.DataFrame(rows),pd.DataFrame(sets,columns=set_columns),pd.DataFrame(starts)

def aggregate(df,group):
    rows=[]
    for keys,g in df[df.scored.eq(True)].groupby(group,dropna=False):
        if not isinstance(keys,tuple):keys=(keys,)
        # Pool counts before dividing; count each captured causal SNP once per dataset.
        row=dict(zip(group,keys));ncs=g.n_cs.sum()
        row.update(cs_coverage=g.covered_cs.sum()/ncs if ncs else np.nan,cs_power=g.covered_causal.sum()/g.L_true.sum(),n_cs=g.n_cs.mean(),
                   n_fits=len(g),n_loci=g.region.nunique(),n_nonconverged=int(g.status.eq('nonconverged').sum()))
        rows.append(row)
    return pd.DataFrame(rows)

def plot_performance(df,ld,out,regions,weights):
    from analysis import performance
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    c=config();order=panels();x=np.arange(len(order));tick=['In-sample']+[p.split('_')[1] for p in order[1:]]
    xlabel='Reference sample size' if c['experiment']=='reference_size' else 'Divergence time (generations)'
    for L in [None]+c['simulation']['L_true']:
        subset=df if L is None else df[df.L_true.eq(L)]
        agg=performance(subset,['h2','panel','method'],regions,weights)
        fig,axes=plt.subplots(len(c['simulation']['h2']),3,figsize=(12,3.7*len(c['simulation']['h2'])),squeeze=False,constrained_layout=True)
        for j,h in enumerate(c['simulation']['h2']):
            for i,(metric,label) in enumerate([('cs_coverage','Coverage'),('cs_power','Power'),('n_cs','Number of reported CSs')]):
                ax=axes[j,i]
                for m in c['methods']:
                    g=agg[(agg.h2==h)&(agg.method==m)&agg.metric.eq(metric)].set_index('panel').reindex(order)
                    midpoint=(g.lower+g.upper)/2
                    ax.errorbar(x,midpoint,yerr=(g.upper-g.lower)/2,fmt='none',ecolor=COLORS[m],elinewidth=.7,capsize=1.5,alpha=.7)
                    ax.plot(x,g.estimate,label=LABELS[m],color=COLORS[m],ls='-',marker={'RSS_weak':'^','RSS_shrinkage':'v','RSS':'s','IW':'o','IW100':'s','RSparsePro':'D'}[m],ms=3,lw=1.7,markerfacecolor='white' if m=='IW' else COLORS[m])
                if metric=='cs_coverage':ax.axhline(.95,color='gray',ls=':',lw=1);ax.set_ylim(0,1.02)
                if metric=='cs_power':
                    vals=agg[(agg.h2==h)&agg.metric.eq(metric)];lo=float(vals.lower.min()) if len(vals) else 0;hi=float(vals.upper.max()) if len(vals) else 1
                    ax.set_ylim(max(0,lo-.06),min(1.02,max(lo+.15,hi+.06)))
                if metric=='n_cs':ax.set_ylim(bottom=0)
                ax.set_xticks(x,tick,rotation=30);ax.set_ylabel(label);ax.grid(alpha=.15)
                if i==0:ax.set_title(f'h² = {100*h:g}%')
                ax.set_xlabel(xlabel)
        handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=3)
        observed=int(subset.status.ne('missing').sum());total=len(subset)
        fig.suptitle(f"{c['experiment']}; {'all causal counts' if L is None else f'L_true = {L}'}; saved {observed}/{total}\nMatched datasets; pooled counts; 95% locus-bootstrap intervals")
        stem='performance_all_L' if L is None else f'performance_L{L}'
        fig.savefig(out/(stem+'.pdf'));fig.savefig(out/(stem+'.png'),dpi=160);plt.close(fig)
    if not ld.empty:
        fig,ax=plt.subplots(figsize=(7,4))
        for length,g in ld.groupby('length_mb'):
            p=g.groupby('panel').relative_frobenius_distance.agg(['mean','sem']).reindex(order)
            ax.errorbar(x,p['mean'],yerr=p['sem'].fillna(0),marker='o',label=f'{length:g} Mb')
        ax.set_xticks(x,tick,rotation=30);ax.set(xlabel=xlabel,ylabel='Relative Frobenius distance');ax.legend();fig.tight_layout();fig.savefig(out/'relative_frobenius.pdf');plt.close(fig)

def histograms(sets,out):
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    x=sets[sets.retained.eq(True)].copy();edges=[0,1,2,5,10,np.inf];labels=['1','2','3-5','6-10','>10']
    x['size_bin']=pd.cut(pd.to_numeric(x['size']),edges,labels=labels)
    count_tables=[];summary_tables=[]
    with PdfPages(out/'credible_set_size_histograms.pdf') as pdf:
        for h in [None]+config()['simulation']['h2']:
            sub=x if h is None else x[x.h2.eq(h)]
            name='pooled' if h is None else str(h)
            full_index=pd.MultiIndex.from_product([panels(),config()['methods'],labels],names=['panel','method','size_bin'])
            counts=sub.groupby(['panel','method','size_bin'],observed=False).size().reindex(full_index,fill_value=0).rename('n_cs').reset_index()
            counts['h2_group']=name;count_tables.append(counts)
            summary=sub.groupby(['panel','method'])['size'].agg(count='count',median='median',q25=lambda s:s.quantile(.25),q75=lambda s:s.quantile(.75),maximum='max').reset_index()
            summary['h2_group']=name;summary_tables.append(summary)
            fig,axes=plt.subplots(2,4,figsize=(12,6.5),constrained_layout=True)
            for ax,p in zip(axes.flat,panels()):
                for j,m in enumerate(config()['methods']):
                    values=counts[counts.panel.eq(p)&counts.method.eq(m)].set_index('size_bin').n_cs.reindex(labels,fill_value=0)
                    width=.8/len(config()['methods'])
                    ax.bar(np.arange(5)+(j-(len(config()['methods'])-1)/2)*width,values,width=width*.95,color=COLORS[m],label=LABELS[m])
                ax.set_xticks(np.arange(5),labels,rotation=25);ax.set(title='In-sample LD' if p=='in_sample' else p,ylabel='Number of reported CSs',xlabel='CS size')
            for ax in list(axes.flat)[len(panels()):]:ax.axis('off')
            handles,names=axes.flat[0].get_legend_handles_labels()
            axes.flat[-1].legend(handles,names,loc='center',frameon=False)
            fig.suptitle(f"{config()['experiment']}; {'all heritabilities' if h is None else f'h2 = {100*h:g}%'}; matched datasets")
            pdf.savefig(fig);plt.close(fig)
    pd.concat(count_tables,ignore_index=True).to_csv(out/'credible_set_size_histogram_counts.csv',index=False)
    pd.concat(summary_tables,ignore_index=True).to_csv(out/'credible_set_size_summary.csv',index=False)


def plot_diagnostics(summary,runtime,out):
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    order=panels();x=np.arange(len(order));ticks=['In-sample']+[p.split('_')[1] for p in order[1:]]
    fig,axes=plt.subplots(1,4,figsize=(13,3.8),constrained_layout=True)
    for ax,metric,title in zip(axes,['fallback_rate','runtime_seconds','median_runtime','nonconvergence_rate'],
        ['Single-effect fallback (L_true > 1)','Mean fitting time','Median fitting time','Reported non-convergence']):
        for method in config()['methods']:
            if metric=='median_runtime':
                g=runtime[runtime.method.eq(method)].set_index('panel').reindex(order)
                ax.plot(x,g.median_seconds,color=COLORS[method],label=LABELS[method],marker='o',ms=3)
            else:
                g=summary[summary.method.eq(method)&summary.metric.eq(metric)].set_index('panel').reindex(order)
                if g.estimate.notna().any():
                    ax.errorbar(x,(g.lower+g.upper)/2,yerr=(g.upper-g.lower)/2,fmt='none',ecolor=COLORS[method],capsize=1.5,alpha=.6)
                    ax.plot(x,g.estimate,color=COLORS[method],label=LABELS[method],marker='o',ms=3)
        if metric in ['runtime_seconds','median_runtime']:ax.set_yscale('log');ax.set_ylabel('Seconds')
        else:ax.set_ylim(-.02,1.02);ax.set_ylabel('Proportion')
        ax.set_xticks(x,ticks,rotation=25);ax.set_title(title,fontsize=10);ax.grid(alpha=.15)
    handles,names=axes[1].get_legend_handles_labels();fig.legend(handles,names,loc='outside lower center',ncol=3)
    fig.savefig(out/'fallback_runtime_nonconvergence.pdf');fig.savefig(out/'fallback_runtime_nonconvergence.png',dpi=160);plt.close(fig)


def main():
    from analysis import matched_cohort,bootstrap_weights,performance,diagnostics
    from runtime_summary import summarize as summarize_runtime
    p=argparse.ArgumentParser();p.add_argument('--experiment',choices=['reference_size','divergence']);a=p.parse_args()
    if a.experiment:os.environ['RCC_EXPERIMENT']=a.experiment
    c=config();out=work()/'report';out.mkdir(exist_ok=True)
    with lock(out/'report.lock'):
        df,sets,starts=collect();df.to_csv(out/'fit_metrics.csv',index=False);sets.to_csv(out/'credible_sets.csv',index=False);starts.to_csv(out/'iw_initializations.csv',index=False)
        matched,keys=matched_cohort(df);keys.to_csv(out/'matched_datasets.csv',index=False)
        saved_availability=df[df.status.ne('missing')].drop_duplicates(['task','h2','panel'])
        cols=['task','region','length_mb','draw','L_true','h2','panel','p','p_study','n_causal_total','n_causal_available','n_causal_missing','missing_causal_indices','causal_availability_ceiling']
        saved_availability.reindex(columns=cols).to_csv(out/'causal_availability.csv',index=False)
        if not saved_availability.empty:
            av=saved_availability.groupby('panel').agg(n_datasets=('task','size'),n_causals=('n_causal_total','sum'),n_available=('n_causal_available','sum'),n_missing=('n_causal_missing','sum'),n_datasets_with_missing=('n_causal_missing',lambda x:int((x>0).sum())))
            av['availability_ceiling']=av.n_available/av.n_causals
            av.to_csv(out/'causal_availability_summary.csv')
        rss=df[df.method.isin(['RSS','RSS_weak','RSS_shrinkage']) & df.scored.eq(True)]
        if not rss.empty:
            rss.groupby(['panel','method']).lambda_used.agg(count='count',mean='mean',median='median',q25=lambda x:x.quantile(.25),q75=lambda x:x.quantile(.75),minimum='min',maximum='max').to_csv(out/'rss_lambda_summary.csv')

        if not matched.empty:
            for method,limit in [('RSS',c['fitting']['rss_max_iter']),('RSS_weak',c['fitting']['rss_max_iter']),('RSS_shrinkage',c['fitting']['rss_max_iter']),('IW',c['fitting']['iw_max_iter']),('IW100',c['fitting']['iw_max_iter'])]:
                g=matched[matched.method.eq(method)]
                assert g.max_iter.eq(limit).all() and g.convergence_tol.eq(1e-4).all()
        # Available-only summaries remain explicit sensitivity/audit tables.
        for label,group in [('pooled',['panel','method']),('all_L',['h2','panel','method']),('by_L',['L_true','h2','panel','method']),('by_length',['length_mb','h2','panel','method'])]:
            aggregate(df,group).to_csv(out/f'performance_available_{label}.csv',index=False)
        available=df[df.status.ne('missing')]
        if not available.empty:
            for label,group in [('by_method',['method']),('by_mismatch',['panel','method']),('by_setting',['length_mb','h2','L_true','panel','method'])]:
                summarize_runtime(available,group).to_csv(out/f'runtime_available_{label}.csv',index=False)
        if not starts.empty:
            starts.groupby(['panel','method','initial_eta0']).agg(n_fits=('converged','size'),n_converged=('converged','sum'),n_chosen=('selected','sum'),median_iterations=('iterations','median'),q90_iterations=('iterations',lambda x:x.quantile(.9)),median_seconds=('elapsed_seconds','median')).to_csv(out/'iw_initialization_summary.csv')
        paths=[region_summary_dir(r)/'ld_diagnostics.csv' for r in range(1,c['simulation']['n_regions']+1)]
        ld=pd.concat([pd.read_csv(path) for path in paths if path.exists()],ignore_index=True) if any(path.exists() for path in paths) else pd.DataFrame()
        ld.to_csv(out/'ld_diagnostics.csv',index=False)
        if not ld.empty:ld[ld.panel.eq('in_sample')].groupby('length_mb').p.agg(count='count',median='median',q25=lambda s:s.quantile(.25),q75=lambda s:s.quantile(.75),minimum='min',maximum='max').to_csv(out/'variant_count_summary.csv')
        completion={'expected':len(df),'saved':len(available),'complete':len(df)==len(available),
            'all_fits_valid':bool(df.scored.eq(True).all()),'matched_datasets':len(keys),'matched_fits':len(matched),
            'expected_datasets':len(task_map())*len(c['simulation']['h2']),
            'by_status':{str(k):int(v) for k,v in df.status.value_counts().items()}}
        atomic_json(out/'completion.json',completion)
        if not matched.empty:
            regions,weights=bootstrap_weights(matched)
            for label,group in [('pooled',['panel','method']),('all_L',['h2','panel','method']),('by_L',['L_true','h2','panel','method']),('by_length',['length_mb','h2','panel','method'])]:
                performance(matched,group,regions,weights).to_csv(out/f'performance_{label}.csv',index=False)
            for label,group in [('by_method',['method']),('by_mismatch',['panel','method']),('by_setting',['length_mb','h2','L_true','panel','method'])]:
                summarize_runtime(matched,group).to_csv(out/f'runtime_matched_{label}.csv',index=False)
            diag=diagnostics(matched,regions,weights);diag.to_csv(out/'fallback_runtime_nonconvergence.csv',index=False)
            plot_diagnostics(diag,summarize_runtime(matched,['panel','method']),out)
            plot_performance(matched,ld,out,regions,weights)
            retained=sets.merge(keys,on=['task','h2'],validate='many_to_one')
            histograms(retained,out)
        atomic_json(out/'run_metadata.json',{'configuration':c,'completion':completion,
            'specification':read(work()/'specification.json'),
            'estimands':{'coverage':'sum covered CS / sum reported CS','power':'sum distinct original causal SNPs captured / sum original L_true, including unavailable causals','power_available':'sum distinct original causal SNPs captured / sum available causal SNPs (auxiliary)' },
            'timing_scope':'Model fitting plus CS construction; includes estimated-RSS lambda estimation, all IW starts and RSparsePro tuning; excludes inputs/outputs, LD generation and process startup',
            'interpretation':'Report observed coverage with uncertainty, including below-target values; no universal 95% calibration or speed guarantee is assumed.'})
        (out/'README.txt').write_text('V9: fresh causal SNPs, normal relative effects and noise for each locus/L/h2/draw; paired across LD and methods; RSS max_iter=100; IW max_iter=200 per start; tol=1e-4 (absolute vs relative). Study-only SNP ascertainment and panel-specific removal of zero-variance genotypes; missing causal SNPs stay in the primary power denominator. Main summaries/plots use the same valid task/h2 datasets for every method and LD setting. Nonconverged valid fits are retained. Available-only tables and terminal errors/missing counts are separate. Coverage pools CSs; power pools distinct captured causal SNPs over total simulated causal SNPs. Zero-CS fits contribute zero power and all their causal SNPs to its denominator. Main intervals resample loci within length strata, keeping all paired settings together. Single-effect fallback is restricted to L_true>1. Runtime tables include mean, median, quartiles, iteration totals, nonconvergence and its fraction of fitting time; all method timers exclude input/output work. CS histograms include in-sample LD and pool/report each h2. complete means all attempts were saved; all_fits_valid additionally excludes terminal errors. Partial results can be biased toward faster/easier datasets. Do not assert coverage/speed claims before inspecting these results.\n')
        temporary=work()/'report.zip.partial'
        with zipfile.ZipFile(temporary,'w',zipfile.ZIP_DEFLATED) as z:
            for f in sorted(out.iterdir()):
                if f.is_file() and f.suffix!='.lock':z.write(f,'report/'+f.name)
        os.replace(temporary,work()/'report.zip')
        print('Report:',out,completion,flush=True)
if __name__=='__main__':main()
