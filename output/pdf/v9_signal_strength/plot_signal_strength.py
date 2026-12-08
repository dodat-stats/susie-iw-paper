"""Plot observed v9 study-wide max |z| by h2 and true causal count.

No association dataset is repeated across methods or reference-LD conditions.
Intervals describe between-dataset variability (quartiles), not uncertainty
in the estimated medians. All samples here have N=200,000.
"""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
SOURCE = ROOT / 'rcc/v9_signal_strength_export/v9_signal_strength.zip'
EXPERIMENTS = ['reference_size', 'divergence']
LS = [1, 2, 3, 5]
HS = [.001, .005, .01]
COLORS = {1:'#0072B2', 2:'#E69F00', 3:'#009E73', 5:'#AA4499'}


def stats(g):
    v = g.max_abs_z
    return dict(n_datasets=len(g), minimum=v.min(), q25=v.quantile(.25),
                median=v.median(), q75=v.quantile(.75), q90=v.quantile(.9),
                q95=v.quantile(.95), maximum=v.max(), mean=v.mean())


def summarize(data, grouping):
    records=[]
    for keys,g in data.groupby(grouping):
        if not isinstance(keys,tuple):keys=(keys,)
        records.append(dict(zip(grouping,keys), **stats(g)))
    return pd.DataFrame(records)


def main():
    sha=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    assert sha==Path(str(SOURCE)+'.sha256').read_text().split()[0]
    with zipfile.ZipFile(SOURCE) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('dataset_max_z.csv'))
        panels=pd.read_csv(z.open('panel_max_z.csv'))
        saved=pd.read_csv(z.open('summary_max_z.csv'))
        audit=json.loads(z.read('audit.json'))
    config=ROOT/'rcc/v9-results/config.json'
    assert hashlib.sha256(config.read_bytes()).hexdigest()==audit['config_sha256']
    assert len(d)==3600 and len(panels)==21600
    assert set(d.experiment)==set(EXPERIMENTS)
    assert d.N.eq(200000).all() and set(d.L_true)==set(LS) and set(d.h2)==set(HS)
    assert not d.duplicated(['experiment','task','h2']).any()
    assert d.groupby(['experiment','L_true','h2']).size().eq(150).all()
    assert d.groupby(['experiment','region','L_true','h2']).draw.nunique().eq(5).all()
    assert np.isfinite(d.max_abs_z).all()
    np.testing.assert_allclose(d.max_abs_z,d.top_z.abs())
    assert (d.max_abs_z>=d.max_abs_z_causal).all()
    for exp in EXPERIMENTS:
        fits=pd.read_csv(ROOT/'rcc/v9-results'/exp/'report/fit_metrics.csv',low_memory=False)
        f=fits[fits.method.eq('RSS')&fits.panel.eq('in_sample')]
        keys=['experiment','task','h2','L_true','region','draw','N','length_mb']
        merged=d[d.experiment.eq(exp)].merge(f,on=keys,validate='one_to_one',suffixes=('_signal','_fit'))
        assert len(merged)==1800 and merged.p_signal.eq(merged.p_study).all()
    # Verify all exported per-experiment quantiles independently.
    checks=summarize(d,['experiment','h2','L_true'])
    for r in checks.itertuples(index=False):
        s=saved[saved.experiment.eq(r.experiment)&saved.h2.eq(r.h2)&saved.L_true.eq(str(r.L_true))]
        assert len(s)==1 and s.n_datasets.iloc[0]==150
        cols=['minimum','q25','median','q75','q90','q95','maximum','mean']
        np.testing.assert_allclose([getattr(r,c) for c in cols],s[cols].iloc[0].to_numpy(float),atol=1e-12)
    d['Nh2']=d.N*d.h2
    d['signal_variance_scale']=d.Nh2/(1-d.h2)
    by_exp=summarize(d,['experiment','N','h2','Nh2','L_true'])
    pooled=summarize(d,['N','h2','Nh2','L_true'])
    by_length=summarize(d,['experiment','length_mb','N','h2','Nh2','L_true'])
    by_exp.to_csv(OUT/'max_z_by_experiment.csv',index=False)
    pooled.to_csv(OUT/'max_z_pooled.csv',index=False)
    by_length.to_csv(OUT/'max_z_by_locus_length.csv',index=False)
    d.to_csv(OUT/'association_signal_strength.csv',index=False)
    pooled['median_IQR']=pooled.apply(lambda r:f'{r["median"]:.1f} [{r.q25:.1f}, {r.q75:.1f}]',axis=1)
    compact=pooled.pivot(index='L_true',columns='h2',values='median_IQR').reindex(LS)
    compact.columns=pd.Index([f'{100*h:g}%' for h in compact.columns],name='h2')
    compact.to_csv(OUT/'median_IQR_table.csv')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
        'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,
        'axes.linewidth':.6,'pdf.fonttype':42,'ps.fonttype':42})
    fig,axes=plt.subplots(1,2,figsize=(8.4,4.5),sharey=True)
    fig.subplots_adjust(left=.08,right=.985,bottom=.25,top=.84,wspace=.17)
    for ax,exp in zip(axes,EXPERIMENTS):
        ax.set_title('Reference-size experiment' if exp=='reference_size' else 'Population-divergence experiment',fontsize=10,pad=10)
        for L in LS:
            g=by_exp[by_exp.experiment.eq(exp)&by_exp.L_true.eq(L)].sort_values('h2')
            x=g.h2.to_numpy()
            ax.plot(x,g['median'],marker='o',color=COLORS[L],lw=1.35,ms=4)
            ax.errorbar(x,g['median'],yerr=np.vstack([g['median']-g.q25,g.q75-g['median']]),
                        fmt='none',ecolor=COLORS[L],elinewidth=.9,capsize=3,capthick=.9)
        ax.set_xlim(.0004,.0106);ax.set_ylim(0,50);ax.set_yticks([0,10,20,30,40,50])
        ax.set_xticks(HS,['0.1%','0.5%','1%'])
        ax.set_xlabel(r'Regional heritability, $h^2$',labelpad=7)
        ax.grid(axis='y',color='#ececec',lw=.5);ax.set_axisbelow(True)
    axes[0].set_ylabel(r'Peak association: $\max_j |z_j|$')
    fig.suptitle(r'Peak association strength by heritability and causal count ($N=200{,}000$)',
                 fontsize=11,y=.97)
    handles=[Line2D([],[],color=COLORS[L],lw=1.35,marker='o',ms=4,label=rf'$L_{{\mathrm{{true}}}}={L}$') for L in LS]
    fig.legend(handles=handles,ncol=4,loc='lower center',bbox_to_anchor=(.52,.025),frameon=False,fontsize=9)
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for ax in axes:
        assert not fig.legends[0].get_window_extent(renderer).overlaps(ax.xaxis.label.get_window_extent(renderer))
    for ext in ['pdf','png']:
        fig.savefig(OUT/f'max-z-by-h2-and-L-v9.{ext}',dpi=220,facecolor='white')
    plt.close(fig)
    result=dict(source_sha256=sha,n_datasets=len(d),N=200000,
        estimand='Study-wide maximum absolute observed Gaussian score sqrt(N)*v',
        plot='Median and interquartile range by experiment, h2 and L_true; 150 datasets per point',
        table='Both experiments pooled; 300 datasets per cell; 1, 1.5, 2 Mb loci pooled',
        pairing='Each association vector counted once; no duplication across LD panels or methods',
        scope='h2 on the horizontal axis; N=200,000 fixed and stated in the title; no subtitle',
        validation='Archive checksum; match to original v9 configuration and fit identities; independent recomputation of all exported subgroup quantiles',
        max_median_difference_between_experiments=float(by_exp.pivot(index=['h2','L_true'],columns='experiment',values='median').diff(axis=1).iloc[:,1].abs().max()),
        panel_filtering_changed_peak_count=int(panels.peak_changed_by_filtering.sum()))
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(compact.to_string())
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
