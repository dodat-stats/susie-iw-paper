"""Compare study size and regional PVE using audited v9 reports (no refitting)."""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
METHODS = ['RSS', 'IW']
PANELS = ['in_sample', 'ref_5000', 'ref_2500', 'ref_1000', 'ref_500', 'ref_250']
COLORS = {'RSS': '#D55E00', 'IW': '#0072B2'}
SETTINGS = [('N20000_h01', 'v9-n20000-results', 20000, .01),
            ('N200000_h001', 'v9-results', 200000, .001),
            ('N200000_h01', 'v9-results', 200000, .01)]
STEM = 'reference-size-sample-size-heritability-v9'
METRICS = {'cs_coverage': ('covered_cs', 'n_cs'),
           'cs_power': ('covered_causal', 'L_true')}


def load_sources():
    sources = {}
    provenance = {}
    for dirname in dict.fromkeys(x[1] for x in SETTINGS):
        base = ROOT/'rcc'/dirname
        archive = base/('v9_n20000_results.zip' if dirname == 'v9-n20000-results' else 'v9_results.zip')
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        assert digest == Path(str(archive)+'.sha256').read_text().split()[0]
        with zipfile.ZipFile(archive) as z:
            for name in z.namelist():
                if name.startswith('reference_size/') or name in ['config.json','DESIGN_CHANGES.json']:
                    assert (base/name).read_bytes() == z.read(name), name
        folder = base/'reference_size/report'
        done = json.loads((folder/'completion.json').read_text())
        cfg = json.loads((folder/'run_metadata.json').read_text())['configuration']
        assert done['complete'] and done['all_fits_valid']
        frame = pd.read_csv(folder/'fit_metrics.csv')
        assert frame.scored.all() and frame.status.isin(['converged','nonconverged']).all()
        assert not frame.duplicated(['task','h2','panel','method']).any()
        assert cfg['simulation']['reference_sizes'] == [5000,2500,1000,500,250]
        assert cfg['fitting']['susieRobust_commit'] == '70136c0c21485c105a350f27711be67df6d075d6'
        sources[dirname] = (frame, pd.read_csv(folder/'performance_all_L.csv'), cfg)
        provenance[dirname] = dict(archive=str(archive.relative_to(ROOT)), sha256=digest, completion=done)
    a = sources['v9-n20000-results'][2]
    b = sources['v9-results'][2]
    for key in ['sequence_lengths','n_regions','n_loci_per_length','n_draws','L_true',
                'reference_sizes','demographic_model','population','dtwf_generations',
                'recombination_rate','mutation_rate','maf_min','variant_selection',
                'causal_configuration','causal_sampling_universe']:
        assert a['simulation'][key] == b['simulation'][key], key
    for key in ['susieR_version','susieRobust_version','susieRobust_commit','L_max',
                'coverage','min_abs_corr','rss_max_iter','rss_tol','iw_max_iter',
                'iw_tol','eta0_initializations','reference_rss_ridge','ser_fallback']:
        assert a['fitting'][key] == b['fitting'][key], key
    return sources, provenance


def summarize(frame, saved, cfg, setting, N, H):
    d = frame[frame.method.isin(METHODS) & np.isclose(frame.h2,H)].copy()
    assert len(d) == 7200 and d.N.eq(N).all()
    assert d.groupby(['panel','method']).size().eq(600).all()
    assert d.groupby(['region','L_true','panel','method']).draw.nunique().eq(5).all()
    assert set(d.panel) == set(PANELS)
    assert d.L_true.eq(d.n_causal_total).all()
    assert d.covered_causal.le(d.n_causal_available).all()
    regions = np.sort(d.region.unique())
    assert len(regions) == 30
    weights = np.zeros((5000,30), dtype=np.int16)
    rng = np.random.default_rng(cfg['reporting']['bootstrap_seed'])
    for length, g in d[['region','length_mb']].drop_duplicates().groupby('length_mb'):
        positions = pd.Index(regions).get_indexer(sorted(g.region))
        assert len(positions) == 10
        weights[:,positions] = rng.multinomial(10,np.full(10,.1),size=5000)
    rows = []
    for (panel,method), g in d.groupby(['panel','method']):
        for metric, (num,den) in METRICS.items():
            counts = g.groupby('region')[[num,den]].sum().reindex(regions,fill_value=0)
            bn = np.sum(weights*counts[num].to_numpy()[None,:],axis=1)
            bd = np.sum(weights*counts[den].to_numpy()[None,:],axis=1)
            draws = np.divide(bn,bd,out=np.full(len(bn),np.nan),where=bd>0)
            lo, hi = np.nanquantile(draws,[.025,.975])
            point = g[num].sum()/g[den].sum()
            old = saved[np.isclose(saved.h2,H)&saved.panel.eq(panel)&saved.method.eq(method)&saved.metric.eq(metric)]
            assert len(old)==1
            np.testing.assert_allclose([point,lo,hi],old[['estimate','lower','upper']].iloc[0].to_numpy(float),rtol=1e-11,atol=1e-12)
            rows.append(dict(setting=setting,N=N,h2=H,panel=panel,method=method,metric=metric,
                             estimate=point,lower=lo,upper=hi,numerator=int(g[num].sum()),
                             denominator=int(g[den].sum()),n_datasets=len(g),n_loci=30,
                             n_nonconverged=int(g.status.eq('nonconverged').sum())))
    return pd.DataFrame(rows)


def main():
    sources, provenance = load_sources()
    summaries = [summarize(*sources[src],sid,N,H) for sid,src,N,H in SETTINGS]
    df = pd.concat(summaries,ignore_index=True)
    df.to_csv(OUT/'performance.csv',index=False)
    comparison = summaries[0].merge(summaries[1],on=['panel','method','metric'],suffixes=('_N20k','_N200k'))
    comparison['difference_percentage_points'] = 100*(comparison.estimate_N20k-comparison.estimate_N200k)
    comparison.to_csv(OUT/'matched_signal_strength_comparison.csv',index=False)
    provenance.update(dict(
        estimands={'coverage':'total CSs containing >=1 causal / total CSs',
                   'power':'total distinct causal SNPs captured / total original causal SNPs'},
        bootstrap='5000 locus resamples within length strata; paired settings within each source; percentile 95% intervals',
        cross_sample_size_comparison='Descriptive comparison of new cohorts, not a paired downsample or equivalence test',
        signal_strength={s:N*H/(1-H) for s,_,N,H in SETTINGS},
        max_absolute_difference_percentage_points=comparison.groupby('metric').difference_percentage_points.apply(lambda s:float(s.abs().max())).to_dict()))
    (OUT/'audit.json').write_text(json.dumps(provenance,indent=2)+'\n')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,
        'xtick.labelsize':7,'ytick.labelsize':7,'axes.linewidth':.55,
        'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs = plt.subplots(2,3,figsize=(7.7,4.65),sharex=True,sharey=True)
    fig.subplots_adjust(left=.075,right=.99,top=.90,bottom=.20,wspace=.16,hspace=.24)
    x = np.arange(len(PANELS))
    for col,(sid,_,N,H) in enumerate(SETTINGS):
        axs[0,col].set_title(rf'$N={N:,},\ h^2={100*H:g}\%$',fontsize=8.5,pad=13)
        for row,(metric,label) in enumerate([('cs_coverage','Coverage'),('cs_power','Power')]):
            ax = axs[row,col]
            ax.set_ylim(0,1.025);ax.set_yticks(np.linspace(0,1,5))
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
            ax.grid(axis='y',color='#eeeeee',linewidth=.55,zorder=0)
            if row==0:ax.axhline(.95,ls=':',lw=.8,color='#777777',zorder=1)
            for method in METHODS:
                g = df[df.setting.eq(sid)&df.method.eq(method)&df.metric.eq(metric)].set_index('panel').reindex(PANELS)
                ax.errorbar(x,(g.lower+g.upper)/2,yerr=(g.upper-g.lower)/2,fmt='none',
                            ecolor=COLORS[method],elinewidth=.6,capsize=1.3,capthick=.6,alpha=.7,zorder=2)
                ax.plot(x,g.estimate,color=COLORS[method],lw=1.1,marker='s' if method=='RSS' else 'o',
                        ms=3.2,markeredgewidth=.8,markerfacecolor=COLORS[method] if method=='RSS' else 'white',
                        label='RSS' if method=='RSS' else 'SuSiE-IW',zorder=3)
            if col==0:ax.set_ylabel(label)
            ax.text(-.10 if col==0 else -.04,1.065,f'{"A" if row==0 else "B"}{col+1}',
                    transform=ax.transAxes,fontsize=9,fontweight='bold')
            ax.set_xticks(x,['In-sample','5k','2.5k','1k','500','250'],rotation=30,ha='right')
            if row==1:ax.set_xlabel(r'Reference size, $N_0$',labelpad=4)
    handles,labels = axs[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.5,.015))
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for ax in axs[1]:
        bounds=[t.get_window_extent(renderer) for t in ax.get_xticklabels()]
        assert all(a.x1<b.x0 for a,b in zip(bounds,bounds[1:]))
    for ext in ['pdf','png','svg']:fig.savefig(OUT/f'{STEM}.{ext}',dpi=220,facecolor='white')
    plt.close(fig)
    print(df.pivot_table(index=['setting','panel','method'],columns='metric',values='estimate').mul(100).round(2).to_string())
    print('Maximum absolute differences (percentage points):',provenance['max_absolute_difference_percentage_points'])

if __name__=='__main__':main()
