"""Merge verified original fit metrics and FiniMOM; paired locus-bootstrap figures."""
import argparse,json,os,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from addon import ROOT,OUTPUT,SETTINGS,connect,freeze,read_result,result_path,write

PANELS=['in_sample','ref_5000','ref_2500','ref_1000','ref_500','ref_250']
METHODS=['RSS','IW','CARMA','CARMA_SuSiE','FiniMOM']
LABELS=['SuSiE-RSS','SuSiE-IW','CARMA','CARMA → SuSiE','FiniMOM']
COLORS=['#D55E00','#0072B2','#009E73','#8C6BB1','#CC79A7']

def performance(df):
    regions=np.sort(df.region.unique());cfg=SETTINGS['reporting']
    W=np.random.default_rng(cfg['bootstrap_seed']).multinomial(len(regions),np.full(len(regions),1/len(regions)),size=cfg['bootstrap_replicates'])
    rows=[]
    for (panel,method),g in df.groupby(['panel','method']):
        by=g.groupby('region').agg(n_cs=('n_cs','sum'),covered_cs=('covered_cs','sum'),
            covered_causal=('covered_causal','sum'),causal_total=('L_true','sum'),
            seconds=('elapsed_seconds','sum'),n=('task','size')).reindex(regions)
        if by.isna().any().any():raise RuntimeError('Unpaired locus cohort')
        row=dict(panel=panel,method=method,n_fits=len(g),n_loci=len(regions),median_seconds=float(g.elapsed_seconds.median()))
        for metric,num,den in [('mean_cs','n_cs','n'),('coverage','covered_cs','n_cs'),('power','covered_causal','causal_total'),('mean_seconds','seconds','n')]:
            x=by[num].to_numpy();y=by[den].to_numpy()
            # Match the original reduction and avoid unnecessary BLAS calls.
            nd=(W*x[None,:]).sum(axis=1);dd=(W*y[None,:]).sum(axis=1)
            boot=np.divide(nd,dd,out=np.full(len(W),np.nan),where=dd>0)
            lo,hi=np.nanquantile(boot,[.025,.975]) if (dd>0).any() else (np.nan,np.nan)
            row.update({metric:x.sum()/y.sum() if y.sum()>0 else np.nan,metric+'_lo':lo,metric+'_hi':hi})
        rows.append(row)
    return pd.DataFrame(rows)

def figure(summary,out,suffix=''):
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42})
    fig,axes=plt.subplots(2,2,figsize=(10.5,8.1))
    fig.subplots_adjust(left=.09,right=.98,bottom=.19,top=.94,hspace=.55,wspace=.28)
    for ax,metric,title,letter in zip(axes.flat,['mean_cs','coverage','power','mean_seconds'],
          ['Reported credible sets','Credible-set coverage','Causal-variant power','Runtime'],'ABCD'):
        for k,(method,label,color) in enumerate(zip(METHODS,LABELS,COLORS)):
            g=summary[summary.method.eq(method)].set_index('panel').reindex(PANELS);y=g[metric].to_numpy()
            ax.errorbar(np.arange(6)+(k-2)*.045,y,yerr=np.maximum(0,np.vstack([y-g[metric+'_lo'],g[metric+'_hi']-y])),
                        label=label,color=color,marker=['*','o','^','s','D'][k],ms=4.8,lw=1.25,capsize=2,elinewidth=.7)
        ax.set_xticks(range(6),['In-sample','5,000','2,500','1,000','500','250'],rotation=25,ha='right')
        ax.set_xlabel(r'Reference size, $N_0$');ax.set_title(title)
        ax.text(-.13,1.05,letter,transform=ax.transAxes,fontweight='bold',fontsize=13)
        ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
        if metric in ('coverage','power'):
            ax.set_ylim(0,1.035);ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        if metric=='coverage':ax.axhline(.95,color='#666666',ls=':',lw=1)
        if metric=='mean_seconds':ax.set_yscale('log');ax.set_ylabel('Mean fitting time (seconds; log scale)')
        else:
            ref=summary[(summary.method=='RSS')&(summary.panel=='in_sample')][metric].iloc[0]
            ax.axhline(ref,color='#666666',ls='--',lw=.8)
            if metric=='mean_cs':ax.set_ylim(bottom=0)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.065),ncol=5,frameon=False,fontsize=9)
    fig.text(.5,.025,'Dashed: in-sample SuSiE-RSS. Dotted: 95% coverage. Bars: 95% paired locus-bootstrap intervals.',ha='center',fontsize=8)
    for ext in ['png','pdf']:fig.savefig(out/f'comparison-with-FiniMOM{suffix}.{ext}',dpi=220)
    plt.close(fig)

def main(base):
    c=connect(base);binding=freeze(c)
    from storage import TaskArchive,fit_key
    out=OUTPUT/'report';out.mkdir(exist_ok=True)
    rows=[];details=[];diagnostics=[]
    for t in c.task_map():
        archive=TaskArchive(t['task'])
        for h in c.config()['simulation']['h2']:
            for panel in PANELS:
                for method in c.config()['methods']:
                    with archive.report_record(fit_key(h,panel,method)) as record:
                        e=c.read(record/'evaluation.json');row=e['row']
                        if any(row[k]!=v for k,v in dict(t,h2=h,panel=panel,method=method).items()):raise RuntimeError('Original fit identity mismatch')
                        rows.append(row)
                path=result_path(t['task'],panel)
                if path.exists() and path.with_suffix('.sha256').exists():
                    e=read_result(path,binding)
                    if e['original_truth_sha256']!=archive.index['records']['truth']['sha256']:raise RuntimeError('Original truth changed')
                    from addon import digest
                    if e['original_ld_fingerprint_sha256']!=digest(c.region_summary_dir(t['region'])/'ld_fingerprint.json'):raise RuntimeError('Original LD identity changed')
                    row=e['row']
                    if any(row[k]!=v for k,v in dict(t,h2=h,panel=panel,method='FiniMOM').items()):raise RuntimeError('Add-on identity mismatch')
                    rows.append(row)
                    ids=dict(task=t['task'],region=t['region'],draw=t['draw'],panel=panel)
                    details.extend(dict(ids,**s) for s in e['credible_sets'])
                    diagnostics.append(dict(ids,**e['diagnostics']))
                else:rows.append(dict(t,h2=h,panel=panel,method='FiniMOM',status='missing',scored=False))
    df=pd.DataFrame(rows)
    if df.duplicated(['task','panel','method']).any():raise RuntimeError('Duplicate comparisons')
    df.to_csv(out/'all_fits.csv',index=False)
    pd.DataFrame(details).to_csv(out/'finimom_credible_sets.csv',index=False)
    pd.DataFrame(diagnostics).to_csv(out/'finimom_diagnostics.csv',index=False)
    fin=df[df.method.eq('FiniMOM')]
    complete=dict(expected_fits=len(df),expected_finimom=len(fin),saved_finimom=int(fin.status.ne('missing').sum()),
                  valid_finimom=int(fin.scored.eq(True).sum()),status_counts=fin.status.value_counts().to_dict(),
                  complete=bool(df.scored.eq(True).all()),binding=binding)
    write(out/'completion.json',complete)
    # Never silently drop failed/slow datasets from the primary paired comparison.
    if complete['complete']:
        summary=performance(df);summary.to_csv(out/'comparison_summary.csv',index=False);figure(summary,out)
        filtered=df.copy();mask=filtered.method.eq('FiniMOM')
        for k in ['n_cs','covered_cs','covered_causal']:filtered.loc[mask,k]=filtered.loc[mask,'purity05_'+k]
        sensitivity=performance(filtered);sensitivity.to_csv(out/'purity05_sensitivity_summary.csv',index=False)
        figure(sensitivity,out,'-purity05-sensitivity')
        df.groupby('method').elapsed_seconds.agg(['count','mean','median','min','max']).to_csv(out/'runtime_seconds.csv')
    write(out/'provenance.json',dict(addon_specification=json.loads((OUTPUT/'specification.json').read_text()),
          settings=SETTINGS,base_configuration=c.config(),completion=complete))
    (out/'README.txt').write_text('Paired extension of the completed CARMA benchmark. Primary FiniMOM sets are native, with no additional purity filter. The separate purity05 sensitivity drops whole sets, never individual members. Fixed 12500 MCMC iterations / 2500 burn-in; completed_unassessed does not imply convergence. Within-chain half comparisons are descriptive only. Timings exclude loading/simulation/storage; native FiniMOM time includes clumping, LD checking, sampling, PIPs and CS. Original IW includes all starts and eigendecomposition; CARMA-SuSiE includes shared CARMA time. Figures require all 3000 planned fits to be valid, without selecting a successful subset.\n')
    temp=OUTPUT/'finimom_addon_results.zip.partial'
    with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.iterdir()):
            if f.is_file():z.write(f,'report/'+f.name)
    target=OUTPUT/'finimom_addon_results.zip';os.replace(temp,target)
    from addon import digest
    target.with_suffix('.zip.sha256').write_text(digest(target)+'  '+target.name+'\n')
    print(json.dumps(complete,indent=2));print('Export:',target)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);a=p.parse_args();main(a.base)
