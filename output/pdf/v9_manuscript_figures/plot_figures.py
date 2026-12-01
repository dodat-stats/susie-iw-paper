"""Completed v9 simulation figure previews, retaining manuscript layouts.

Performance and diagnostics use audited v9 summaries. Parameter medians and
intervals use selected IW fits before SER fallback and separately estimated RSS shrinkage.
"""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, LogLocator, NullFormatter, NullLocator, MaxNLocator
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
SOURCE=ROOT/"rcc/v9-results"
SER_SOURCE=ROOT/"rcc/v9-ser-addon-results"
METHODS=["RSS","RSS_weak","RSS_shrinkage","IW","IW100","RSparsePro"]
FIGURE2_METHODS=METHODS+["SER"]
COLORS={"RSS_weak":"#E69F00","RSS_shrinkage":"#CC79A7","RSS":"#D55E00","IW":"#0072B2","IW100":"#009E73","RSparsePro":"#8C6BB1"}
LABELS={"RSS_weak":r"RSS ($\lambda=0.001$)","RSS_shrinkage":r"RSS (estimated $\lambda$)","RSS":"RSS","IW":"SuSiE-IW","IW100":"SuSiE-IW100","RSparsePro":"RSparsePro"}
MARKERS={"RSS_weak":"v","RSS_shrinkage":"^","RSS":"s","IW":"o","IW100":"o","RSparsePro":"D"}
COLORS["SER"]="#8C564B"
LABELS["SER"]=r"SER ($L=1$)"
MARKERS["SER"]="o"
FALLBACK_METHODS=["IW","IW100","RSparsePro"]
DESIGNS={
 "reference_size":dict(values=[5000,2500,1000,500,250],prefix="ref_",xlabel=r"Reference size, $N_0$"),
 "divergence":dict(values=[1,100,150,200,250],prefix="B_",xlabel=r"Divergence time, $T$")}
for d in DESIGNS.values():d["panels"]=["in_sample"]+[d["prefix"]+str(v) for v in d["values"]]
NAME="Figure2-combined-mismatch-v9-susieRobust9015"


def bootstrap(df, experiment):
    regions = np.sort(df.region.unique())
    lookup = {r:i for i,r in enumerate(regions)}
    rng = np.random.default_rng(20261106 + list(DESIGNS).index(experiment))
    weights = np.zeros((5000,len(regions)),dtype=np.int16)
    loci = df[["region","length_mb"]].drop_duplicates()
    assert len(loci)==30 and not loci.region.duplicated().any()
    for _,g in loci.groupby("length_mb"):
        pos = np.array([lookup[r] for r in sorted(g.region)])
        assert len(pos)==10
        weights[:,pos] = rng.multinomial(len(pos),np.full(len(pos),1/len(pos)),size=5000)
    return regions,weights


def audit_performance(df, table, grouping, regions, weights):
    metrics = dict(cs_coverage=("covered_cs","n_cs"),cs_power=("covered_causal","L_true"),n_cs=("n_cs","_one"))
    df = df.assign(_one=1)
    for keys,g in df.groupby(grouping):
        if not isinstance(keys,tuple): keys=(keys,)
        rows=table
        for key,val in zip(grouping,keys): rows=rows[rows[key].eq(val)]
        assert len(rows)==3
        for metric,(num,den) in metrics.items():
            point=g[num].sum()/g[den].sum()
            row=rows[rows.metric.eq(metric)].iloc[0]
            totals=g.groupby("region")[[num,den]].sum().reindex(regions,fill_value=0)
            bn=np.sum(weights*totals[num].to_numpy()[None,:],axis=1)
            bd=np.sum(weights*totals[den].to_numpy()[None,:],axis=1)
            draws=np.divide(bn,bd,out=np.full(5000,np.nan),where=bd>0)
            finite=draws[np.isfinite(draws)]
            lo,hi=np.quantile(finite,[.025,.975])
            np.testing.assert_allclose([point,lo,hi],[row.estimate,row.lower,row.upper],atol=1e-12,rtol=1e-12)
            assert row.n_fits==len(g) and row.n_loci==30 and row.n_valid_bootstrap==len(finite)




def style(method):
 return dict(color=COLORS[method],marker=MARKERS[method],linewidth=1.0,linestyle="--" if method in ["RSS_weak","SER"] else "-." if method=="RSS_shrinkage" else "-",
   markersize=2.0 if method=="SER" else 3.3 if method=="RSS" else 3.0,
   markerfacecolor="white" if method in ["IW","IW100"] else COLORS[method],
   markeredgewidth=.4 if method=="SER" else .75,zorder=5 if method in ["IW","IW100"] else 3)


def setup_style():
 plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"axes.labelsize":7,
 "xtick.labelsize":6,"ytick.labelsize":6.5,"axes.linewidth":.55,"pdf.fonttype":42,
 "ps.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})


def power_axis(ax, lower, upper):
 ax.set_ylim(lower,upper)
 ticks=MaxNLocator(nbins=3,steps=[1,2,2.5,5,10]).tick_values(lower,upper)
 ax.set_yticks([x for x in ticks if lower-1e-9<=x<=upper+1e-9])
 ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))


def curve(ax,x,g,method,band=False):
 lo,hi=g.lower.to_numpy(),g.upper.to_numpy()
 if band:ax.fill_between(x,lo,hi,color=COLORS[method],alpha=.12,linewidth=0)
 else:ax.errorbar(x,(lo+hi)/2,yerr=(hi-lo)/2,fmt="none",ecolor=COLORS[method],elinewidth=.55,capsize=1.25,capthick=.55,alpha=.65)
 ax.plot(x,g.estimate,**style(method))


def save(fig,name):
 fig.canvas.draw();renderer=fig.canvas.get_renderer()
 for ax in fig.axes:
  boxes=[t.get_window_extent(renderer) for t in ax.get_xticklabels() if t.get_visible()]
  assert all(a.x1<b.x0 for a,b in zip(boxes,boxes[1:])),(name,"overlapping tick labels")
  for legend in fig.legends:
   assert not legend.get_window_extent(renderer).overlaps(ax.xaxis.label.get_window_extent(renderer)),(name,"legend/xlabel overlap")
 for ext in ["pdf","png","svg"]:fig.savefig(OUT/(name+"."+ext),dpi=300,facecolor="white")
 plt.close(fig)


def interval(point,samples,**kwargs):
 lo,hi=np.quantile(samples,[.025,.975])
 return dict(estimate=float(point),lower=float(lo),upper=float(hi),n_valid_bootstrap=len(samples),**kwargs)


def bootstrap_medians(g,metric,regions,weights):
 order=np.argsort(g[metric].to_numpy(),kind="stable");values=g[metric].to_numpy()[order]
 index=pd.Index(regions).get_indexer(g.region.to_numpy()[order])
 assert (index>=0).all() and np.isfinite(values).all() and (values>0).all()
 def evaluate(w):
  cumulative=np.cumsum(w[:,index],axis=1);total=cumulative[:,-1]
  assert (total>0).all()
  lower=np.argmax(cumulative>((total-1)//2)[:,None],axis=1)
  upper=np.argmax(cumulative>(total//2)[:,None],axis=1)
  return (values[lower]+values[upper])/2
 point=np.median(values)
 np.testing.assert_allclose(evaluate(np.ones((1,len(regions)),dtype=int)),[point])
 samples=np.concatenate([evaluate(weights[i:i+128]) for i in range(0,len(weights),128)])
 return interval(point,samples,n_fits=len(g),n_loci=g.region.nunique(),metric=metric)


def summaries():
 archive=SOURCE/"v9_results.zip"
 sha=hashlib.sha256(archive.read_bytes()).hexdigest()
 assert sha==(SOURCE/"v9_results.zip.sha256").read_text().split()[0]
 # Verify every extracted report against the downloaded archive.
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None
  for name in z.namelist():
   if not name.endswith('/'):
    assert (SOURCE/name).read_bytes()==z.read(name), name
 all_perf=[];all_params=[];all_ld=[];all_comp=[];counts=[];all_h=[]
 for exp,d in DESIGNS.items():
  base=SOURCE/exp/"report";df=pd.read_csv(base/"fit_metrics.csv")
  complete=json.loads((base/"completion.json").read_text())
  cfg=json.loads((base/"run_metadata.json").read_text())["configuration"]
  assert cfg["fitting"]["susieRobust_commit"]=="70136c0c21485c105a350f27711be67df6d075d6"
  assert cfg["fitting"]["susieRobust_version"]=="0.0.0.9015"
  assert cfg["simulation"]["independent_h2_draws"] is True
  assert cfg["simulation"]["reference_sizes"]==DESIGNS["reference_size"]["values"]
  assert cfg["simulation"]["divergence_times"]==DESIGNS["divergence"]["values"]
  assert complete['complete'] and complete['all_fits_valid'] and complete['matched_datasets']==1800
  assert len(df)==64800 and not df.duplicated(['task','h2','panel','method']).any()
  assert set(df.panel)==set(d['panels']) and set(df.method)==set(METHODS)
  assert df.scored.eq(True).all() and df.status.isin(['converged','nonconverged']).all()
  assert df.groupby(['panel','method']).size().eq(1800).all()
  assert df.groupby(['region','h2','L_true','panel','method']).draw.nunique().eq(5).all()
  assert df.groupby('status').size().to_dict()==complete['by_status']
  assert (df.n_causal_total == df.L_true).all()
  assert (df.n_causal_available + df.n_causal_missing == df.L_true).all()
  assert df.covered_causal.le(df.n_causal_available).all()
  np.testing.assert_allclose(df.cs_power,df.covered_causal/df.L_true)
  assert df.loc[df.method.eq('RSS'),'lambda_used'].eq(0).all()
  assert df.loc[df.method.eq('RSS_weak'),'lambda_used'].eq(.001).all()
  learned=df[df.method.eq('RSS_shrinkage')]
  np.testing.assert_allclose(learned.lambda_used,learned.lambda_hat)
  assert df.loc[df.method.isin(['IW','IW100']),'max_iter'].eq(200).all()
  audit_cs_counts(df,pd.read_csv(base/'credible_sets.csv'))
  regions,weights=bootstrap(df,exp)
  perf=pd.read_csv(base/"performance_pooled.csv")
  perf=perf[perf.metric.isin(["cs_coverage","cs_power","n_cs"])].copy()
  by_h=pd.read_csv(base/"performance_all_L.csv")
  by_h=by_h[by_h.metric.isin(["cs_coverage","cs_power","n_cs"])].copy()
  audit_performance(df,perf,['panel','method'],regions,weights)
  audit_performance(df,by_h,['h2','panel','method'],regions,weights)
  perf.insert(0,"experiment",exp);all_perf.append(perf)
  by_h.insert(0,"experiment",exp);all_h.append(by_h)
  for (panel,method),g in df[df.method.isin(['IW','IW100']) & df.panel.ne('in_sample') & df.status.eq('converged')].groupby(['panel','method']):
   for metric in ['eta0','lambda']:
    all_params.append(dict(experiment=exp,panel=panel,method=method,**bootstrap_medians(g,metric,regions,weights)))
  # RSS shrinkage is estimated before fine-mapping; retain its finite
  # estimates even if the subsequent RSS fit does not converge.
  for panel,g in learned[learned.panel.ne('in_sample')].groupby('panel'):
   g=g.assign(**{'lambda':g.lambda_hat})
   assert len(g)==1800 and np.isfinite(g['lambda']).all()
   all_params.append(dict(experiment=exp,panel=panel,method='RSS_shrinkage',
      **bootstrap_medians(g,'lambda',regions,weights)))
  ld=pd.read_csv(base/"ld_diagnostics.csv")
  assert len(ld)==180 and not ld.duplicated(['region','panel']).any()
  for panel in d['panels'][1:]:
   vals=ld[ld.panel.eq(panel)].set_index('region').loc[regions,'relative_frobenius_distance'].to_numpy()
   samples=np.sum(weights*vals[None,:],axis=1)/weights.sum(axis=1)
   all_ld.append(dict(experiment=exp,panel=panel,**interval(vals.mean(),samples,n_loci=30)))
  comp=pd.read_csv(base/"fallback_runtime_nonconvergence.csv")
  comp=comp[comp.metric.isin(['runtime_seconds','fallback_rate'])].copy()
  for r in comp.itertuples():
   g=df[df.panel.eq(r.panel)&df.method.eq(r.method)]
   value='elapsed_seconds'
   if r.metric=='fallback_rate':
    g=g[g.L_true.gt(1)];assert len(g)==1350
    if r.method=='RSparsePro':np.testing.assert_array_equal(g.fallback_single_effect,g.model_L.eq(1))
    value='fallback_single_effect'
   sums=g.groupby('region')[value].agg(['sum','size']).reindex(regions)
   draws=np.sum(weights*sums['sum'].to_numpy()[None,:],axis=1)/np.sum(weights*sums['size'].to_numpy()[None,:],axis=1)
   np.testing.assert_allclose([r.estimate,r.lower,r.upper],[g[value].mean(),*np.quantile(draws,[.025,.975])],atol=1e-12)
  comp.insert(0,'experiment',exp);all_comp.append(comp)
  counts.append(dict(experiment=exp,**complete,n_loci=30,fallback_datasets=1350))
 perf=pd.concat(all_perf,ignore_index=True);params=pd.DataFrame(all_params);distances=pd.DataFrame(all_ld);comp=pd.concat(all_comp,ignore_index=True)
 by_h=pd.concat(all_h,ignore_index=True)
 conditional=by_h[by_h.experiment.eq('divergence') & by_h.h2.isin([.001,.01]) & by_h.metric.isin(['cs_coverage','cs_power'])].copy()
 assert len(conditional)==144 and len(params)==50 and len(perf)==216 and len(distances)==10 and len(comp)==108 and len(by_h)==648
 for name,table in [('combined_performance',perf),('combined_parameters',params),('combined_ld_distance',distances),('heritability_performance',conditional),('fallback_runtime',comp),('performance_by_h2',by_h)]:
  table.to_csv(OUT/(name+'.csv'),index=False)
 provenance=dict(source_zip=str(archive.relative_to(ROOT)),source_sha256=sha,cohorts=counts,
  source_version='susieRobust 0.0.0.9015 / susieR 0.16.6',
  intervals='5000 paired locus-bootstrap resamples within length strata',bootstrap_seeds=[20261106,20261107],
  parameters='Median selected core IW/IW100 eta0/lambda among converged fits before fallback; RSS lambda from null-MLE for all 1800 datasets per condition, including downstream nonconverged RSS fits',
  performance='Pooled covered sets / reported sets; pooled distinct causal SNPs captured / total causal SNPs; mean CS count',
  figure2_layout='3 rows: 3 performance panels in A, 3 in B, 4 parameter panels grouped as C/D; coverage and power share a 0-100% scale; LD distance is in Supplementary Figures 2A and 3A',
  figure3_layout='3x3: A reference-size coverage; B divergence coverage; C1/C2 runtime; C3 pooled paired CS sizes. SI shows separate paired CS-size histograms.',
  per_h2_layout='3 rows x 3 columns: coverage / power / mean CS count by h2=0.1%,0.5%,1%; one figure per experiment',
  numbering_note='Standalone files use requested Figure 2/3 names; manuscript retains existing automatic numbering and figure labels.',
  audits='Archive checksum and extracted files; fit-level CS coverage counts and distinct-causal unions; all plotted performance and computational estimates/intervals independently recomputed',
  finite_nonconverged_fits_included_in_performance_and_runtime=True,
  methods=LABELS,baseline_RSS_marker="filled square",IW100_marker="open circle",
  filtering='Study-only ascertainment; zero-variance variants removed separately per reference panel; missing causal variants remain in power denominator',
  ld_distance='R0_A versus R_AA on each reference-panel SNP subset; each locus counted once')
 (OUT/'figure_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
 return by_h,comp


def audit_cs_counts(df,cs):
 key=['task','h2','panel','method']
 assert not cs.duplicated(key+['native_cs_index']).any()
 retained=cs[cs.retained.eq(True)]
 assert retained.loc[retained.method.ne('RSparsePro'),'purity'].ge(.5).all()
 counts={}
 for row in retained.itertuples(index=False):
  k=(row.task,row.h2,row.panel,row.method)
  n,c,u=counts.setdefault(k,[0,0,set()])
  indices=json.loads(row.causal_indices)
  assert len(indices)==row.causal_count and bool(indices)==row.contains_causal
  u.update(indices);counts[k]=[n+1,c+int(row.contains_causal),u]
 for row in df.itertuples(index=False):
  n,c,u=counts.get((row.task,row.h2,row.panel,row.method),(0,0,set()))
  assert (n,c,len(u))==(row.n_cs,row.covered_cs,row.covered_causal)
  assert len(u)<=row.L_true


def ser_summaries():
    """Audit the completed independent SER add-on and preserve baseline estimates."""
    archive=SER_SOURCE/'v9_ser_addon_results.zip'
    digest=hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest==(SER_SOURCE/'v9_ser_addon_results.zip.sha256').read_text().split()[0]
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for name in z.namelist():
            if not name.endswith('/'):
                assert (SER_SOURCE/name).read_bytes()==z.read(name),name
    cohorts=[];pooled=[];by_h=[]
    metrics=['cs_coverage','cs_power','n_cs']
    for exp,d in DESIGNS.items():
        report=SER_SOURCE/exp/'report';original=SOURCE/exp/'report'
        metadata=json.loads((report/'run_metadata.json').read_text())
        old=json.loads((original/'run_metadata.json').read_text())
        cfg=metadata['configuration'];done=metadata['completion']
        assert done==json.loads((report/'completion.json').read_text())
        assert done['complete'] and done['all_fits_valid']
        assert done['saved']==10800 and done['combined_matched_datasets']==1800
        assert done['by_status']=={'converged':10800}
        assert done['fallback_validation_discrepancies']==0
        assert cfg['ser']['L']==1 and cfg['methods']==['SER']
        for key in ['simulation','fitting','seed']:
            assert cfg[key]==old['configuration'][key],key
        identity=pd.read_csv(report/'dataset_identity.csv')
        assert len(identity)==30 and identity.region.nunique()==30 and identity.exact_match.eq(True).all()
        checks=pd.read_csv(report/'fallback_validation.csv')
        assert len(checks)==done['fallback_validation_n'] and checks.fallback_validation_passed.eq(True).all()
        ser=pd.read_csv(report/'fit_metrics.csv')
        joined=pd.read_csv(report/'combined_fit_metrics.csv',low_memory=False)
        baseline=pd.read_csv(original/'fit_metrics.csv')
        keys=['task','h2','panel','method']
        order=lambda f:f.sort_values(keys).reset_index(drop=True)
        pd.testing.assert_frame_equal(order(joined[joined.method.isin(METHODS)])[baseline.columns],
            order(baseline),check_dtype=False,atol=1e-12,rtol=1e-12)
        pd.testing.assert_frame_equal(order(joined[joined.method.eq('SER')])[ser.columns],
            order(ser),check_dtype=False,atol=1e-12,rtol=1e-12)
        assert len(ser)==10800 and len(joined)==75600 and not joined.duplicated(keys).any()
        assert ser.status.eq('converged').all() and ser.scored.eq(True).all()
        assert ser.model_L.eq(1).all() and ser.n_cs.isin([0,1]).all()
        assert ser.max_iter.eq(100).all() and ser.convergence_tol.eq(1e-4).all()
        assert ser.lambda_used.eq(0).all()
        assert ser.n_causal_total.eq(ser.L_true).all()
        np.testing.assert_allclose(ser.cs_power,ser.covered_causal/ser.L_true)
        audit_cs_counts(ser,pd.read_csv(report/'credible_sets.csv'))
        assert joined.groupby(['panel','method']).size().eq(1800).all()
        assert set(joined.method)==set(FIGURE2_METHODS) and set(joined.panel)==set(d['panels'])
        regions,weights=bootstrap(joined,exp)
        for new_name,old_name,groups,bucket in [
            ('combined_performance_pooled.csv','performance_pooled.csv',['panel','method'],pooled),
            ('combined_performance_by_h2.csv','performance_all_L.csv',['h2','panel','method'],by_h)]:
            table=pd.read_csv(report/new_name);table=table[table.metric.isin(metrics)].copy()
            previous=pd.read_csv(original/old_name);previous=previous[previous.metric.isin(metrics)].copy()
            sort_keys=groups+['metric']
            pd.testing.assert_frame_equal(table[table.method.isin(METHODS)].sort_values(sort_keys).reset_index(drop=True),
                previous.sort_values(sort_keys).reset_index(drop=True),check_dtype=False,atol=1e-12,rtol=1e-12)
            audit_performance(joined,table,groups,regions,weights)
            table.insert(0,'experiment',exp);bucket.append(table)
        cohorts.append(dict(experiment=exp,**done))
    pooled=pd.concat(pooled,ignore_index=True);by_h=pd.concat(by_h,ignore_index=True)
    assert len(pooled)==252 and len(by_h)==756
    pooled.to_csv(OUT/'combined_performance_with_SER.csv',index=False)
    by_h.to_csv(OUT/'performance_by_h2_with_SER.csv',index=False)
    provenance=dict(source_zip=str(archive.relative_to(ROOT)),source_sha256=digest,cohorts=cohorts,
        methods={m:LABELS[m] for m in FIGURE2_METHODS},SER_style='muted brown (#8C564B), small filled dots (2 pt; IW open circles 3 pt), dashed line',
        SER_settings='Native susieR 0.16.6 susie_ss; original baseline RSS settings except L=1',
        figures_updated=['main Figure 2','Supplementary Figure 1','Supplementary Figure 2'],
        main_parameter_methods={'eta0':['IW'],'lambda':['RSS_shrinkage','IW']},
        supplementary_parameter_methods={'eta0':['IW','IW100'],'lambda':['RSS_shrinkage','IW','IW100']},
        original_six_method_estimates_and_intervals_unchanged=True,
        intervals='5000 paired locus-bootstrap resamples within length strata',
        audits='ZIP SHA256 and extracted contents; exact-LD audits; paired identities; per-fit CS counts and distinct causal unions; every performance estimate and interval recomputed')
    (OUT/'ser_figure_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    return provenance


def setup_axis(ax, title, values, oracle=False):
    ax.set_title(title, fontsize=7.6, pad=5, fontweight="normal")
    # Short reference-size labels leave space between adjacent categories at
    # publication width. Their numerical values and x positions are unchanged.
    numeric_labels = [f"{v/1000:g}k" if v >= 1000 else str(v) for v in values]
    labels = (["In-sample"] if oracle else []) + numeric_labels
    ax.set_xticks(np.arange(len(labels)), labels)
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right", rotation_mode="anchor")
    ax.set_xlim(-.25, len(labels)-.75)
    ax.tick_params(length=2, width=.45, pad=2, labelsize=6.3, color="#666666")
    ax.grid(axis="y", color="#ECEEF1", linewidth=.30)
    ax.set_axisbelow(True)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color("#666666")
        ax.spines[side].set_linewidth(.45)


def heading(fig, letter, title, left, height_inches):
    fig.text(left, height_inches/fig.get_figheight(), letter, fontsize=9.5, fontweight="bold", va="baseline")
    fig.text(left+.032, height_inches/fig.get_figheight(), title, fontsize=8.2, fontweight="normal", va="baseline")


def center(axes):
    return (axes[0].get_position().x0 + axes[-1].get_position().x1)/2


def figure1():
    paths = [OUT / (n + ".csv") for n in
             ["combined_performance_with_SER", "combined_parameters"]]
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    perf, params = [pd.read_csv(p) for p in paths]
    assert (len(perf), len(params)) == (252, 50)
    params=params[params.method.ne('IW100')].copy()
    assert len(params)==30
    setup_style()
    plt.rcParams.update({"axes.labelsize": 7, "xtick.labelsize": 6.3, "ytick.labelsize": 6.3})
    fig = plt.figure(figsize=(7.2, 7.7))
    performance_grid = fig.add_gridspec(2, 3, left=.065, right=.990, wspace=.28)
    axes = np.array([[fig.add_subplot(performance_grid[row, col]) for col in range(3)]
                     for row in range(2)])
    parameter_grid = fig.add_gridspec(1, 4, left=.065, right=.990, wspace=.34)
    parameter_axes_all = [fig.add_subplot(parameter_grid[0, col]) for col in range(4)]
    bottoms = [5.65, 3.27]
    panel_height = 1.55
    for row, bottom in enumerate(bottoms):
        for ax in axes[row]:
            box = ax.get_position()
            ax.set_position([box.x0, bottom/fig.get_figheight(), box.width,
                             panel_height/fig.get_figheight()])

    for row, letter in enumerate("AB"):
        title = "Reference-size simulation" if row % 2 == 0 else "Population-divergence simulation"
        heading(fig, letter, title, axes[row, 0].get_position().x0-.012,
                bottoms[row]+panel_height+.25)
    parameter_bottom, parameter_height = .88, 1.15
    for ax in parameter_axes_all:
        box = ax.get_position()
        ax.set_position([box.x0, parameter_bottom/fig.get_figheight(), box.width,
                         parameter_height/fig.get_figheight()])
    for col, letter, title in [(0, "C", "Estimated parameters in\nreference-size simulation"),
                               (2, "D", "Estimated parameters in\npopulation-divergence simulation")]:
        left = parameter_axes_all[col].get_position().x0-.012
        top = (parameter_bottom+parameter_height+.52)/fig.get_figheight()
        fig.text(left, top, letter, fontsize=9.5, fontweight="bold", va="top")
        fig.text(left+.032, top, title, fontsize=8.2, fontweight="normal",
                 va="top", linespacing=1.1)

    cs_max = np.ceil(perf.loc[perf.metric.eq("n_cs"), "upper"].max()/2)*2
    plotted = {"performance": 0, "parameters": 0}

    for row, (experiment, d) in enumerate(DESIGNS.items()):
        xp, xd = np.arange(len(d["panels"])), np.arange(len(d["values"]))

        for col, (metric, title) in enumerate([
            ("n_cs", "Number of reported CSs"), ("cs_coverage", "Coverage"), ("cs_power", "Power")]):
            ax = axes[row, col]
            setup_axis(ax, title, d["values"], oracle=True)
            for m in FIGURE2_METHODS:
                g = perf[perf.experiment.eq(experiment) & perf.method.eq(m) & perf.metric.eq(metric)].set_index("panel").loc[d["panels"]]
                plotted["performance"] += len(g)
                curve(ax, xp, g, m)
                if m == "RSS":
                    ax.axhline(g.loc["in_sample", "estimate"], color="#444444",
                               ls=(0, (4, 2)), lw=.7, zorder=1)
            if metric in ["cs_coverage", "cs_power"]:
                # Use the same scale so equal percentage-point gaps have
                # equal visual size in the main coverage and power panels.
                ax.set_ylim(0, 1)
                ax.set_yticks([0, .25, .5, .75, 1])
                ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
                if metric == "cs_coverage":
                    ax.axhline(.95, color="#858585", ls=(0, (1, 2)), lw=.75, zorder=1)
            else:
                ax.set_ylim(0, cs_max+.15)
                ax.set_yticks(np.arange(0, cs_max+.1, 2))
        fig.text(center(axes[row]), (bottoms[row]-.38)/fig.get_figheight(), d["xlabel"],
                 fontsize=7.3, ha="center", va="center")

        parameter_axes = parameter_axes_all[2*row:2*row+2]
        for j, metric in enumerate(["eta0", "lambda"]):
            ax = parameter_axes[j]
            setup_axis(ax, "Concentration" if metric == "eta0" else "Shrinkage", d["values"])
            for m in (["RSS_shrinkage", "IW"] if metric == "lambda" else ["IW"]):
                g = params[params.experiment.eq(experiment) & params.method.eq(m) & params.metric.eq(metric)].set_index("panel").loc[d["panels"][1:]]
                plotted["parameters"] += len(g)
                curve(ax, xd, g, m, band=True)
            ax.set_yscale("log")
            ax.set_ylabel(r"$\widehat{\eta}_0$" if metric == "eta0" else r"$\widehat{\lambda}$", fontsize=7, labelpad=3)
            ax.yaxis.set_minor_locator(LogLocator(base=10, subs=[]))
            ax.yaxis.set_minor_formatter(NullFormatter())
            both = params[params.metric.eq(metric)]
            lower, upper = both.lower.min()*.75, both.upper.max()*1.3
            if metric == 'eta0':
                lower=10.0**np.floor(np.log10(lower))
            ax.set_ylim(lower, upper)
            ax.set_yticks(10.0**np.arange(np.ceil(np.log10(lower)), np.floor(np.log10(upper))+1))
        fig.text(center(parameter_axes), (parameter_bottom-.28)/fig.get_figheight(),
                 d["xlabel"], fontsize=7.3, ha="center", va="center")

    assert plotted == {"performance": len(perf), "parameters": len(params)}
    handles = [Line2D([0], [0], label=LABELS[m], **style(m)) for m in FIGURE2_METHODS]
    handles += [Line2D([0], [0], color="#444444", lw=.7, ls=(0, (4, 2)), label="RSS (in-sample LD)"),
                Line2D([0], [0], color="#858585", lw=.75, ls=(0, (1, 2)), label="95% target")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.525, .005), ncol=3,
               frameon=False, fontsize=6.6, columnspacing=1.05, handlelength=1.8, handletextpad=.45)
    # Check tick text for overlap at the actual export size.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        boxes = [tick.get_window_extent(renderer) for tick in ax.get_xticklabels() if tick.get_visible()]
        assert all(a.x1 < b.x0 for a, b in zip(boxes, boxes[1:])), (
            ax.get_title(), [tick.get_text() for tick in ax.get_xticklabels()],
            [round(b.x0-a.x1, 2) for a, b in zip(boxes, boxes[1:])])
    save(fig, NAME)
    assert hashes == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def paired_size_bars(ax,hist,n_pairs,ylim,legend=False,show_count=True):
    for j,(method,label,color) in enumerate([
        ('IW','SuSiE-IW',COLORS['IW']),('RSS_in_sample','In-sample RSS',COLORS['RSS'])]):
        ax.bar(np.arange(len(hist))+(j-.5)*.34,hist[method],width=.32,color=color,label=label)
    ax.set_xticks(np.arange(len(hist)),hist.index)
    ax.set_xlabel('CS size (SNPs)');ax.set_ylabel('Number of paired CSs')
    ax.set_ylim(0,ylim)
    ax.yaxis.set_major_formatter(lambda y,pos:f'{y/1000:g}k' if y>=1000 else f'{y:g}')
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.tick_params(length=2,width=.45,pad=2)
    if show_count:
        ax.text(.03,.76 if legend else .98,f'{n_pairs:,} pairs',ha='left',va='top',
                transform=ax.transAxes,fontsize=6)
    if legend:ax.legend(loc='upper right',frameon=False,fontsize=6,handlelength=1.1)


def figure3(perf,comp,only_si=False,only_main=False):
    from paired_cs import prepare,histogram,summary,PAIR_KEYS
    setup_style()
    experiments=['reference_size','divergence']
    results={exp:prepare(SOURCE,OUT,exp,DESIGNS[exp]['panels'][1:]) for exp in experiments}
    # Match within each experiment first, then concatenate the pairs. Reused
    # task/SNP identifiers across experiments must never create new matches.
    pairs=pd.concat([results[exp][0] for exp in experiments],ignore_index=True)
    assert not pairs.duplicated(PAIR_KEYS).any()
    assert len(pairs)==sum(len(results[exp][0]) for exp in experiments)==31847
    hist=histogram(pairs)
    np.testing.assert_array_equal(hist,sum((results[exp][1] for exp in experiments)))
    details=dict(**summary(pairs),per_experiment={exp:results[exp][2] for exp in experiments},
        pairing='Distinct IW/in-sample RSS CS pairs sharing a true study-index SNP within the same experiment, task, h2 and reference-panel comparison',
        pooling='Concatenate pairs across experiments; sum histogram counts, without averaging or reweighting experiments',
        inclusion='Reported purity-filtered sets; usual IW fallback and valid nonconverged fits included',
        weighting='One size from each member per qualifying pair; sets may recur across pairs and reference conditions',
        coverage_heritabilities=[.001,.005,.01],
        layout='3x3: A reference-size coverage; B divergence coverage; C1/C2 runtimes; C3 pooled paired CS sizes',
        supplementary_layout='Separate paired CS-size histograms for reference size (A) and divergence (B)',
        methods=METHODS,performance_and_runtime_estimates_unchanged=True,
        pooled_histogram_equals_sum_of_separate_histograms=True)
    pairs.to_csv(OUT/'paired_cs_IW_vs_in_sample_RSS_pooled.csv',index=False)
    hist.to_csv(OUT/'paired_cs_IW_vs_in_sample_RSS_pooled_histogram.csv')
    (OUT/'figure3_combined_paired_cs_provenance.json').write_text(json.dumps(details,indent=2)+'\n')

    if not only_si:
        fig=plt.figure(figsize=(7.2,7.6))
        axes=[]
        for bottom,top in [(5.69,6.94),(3.29,4.54),(1.1,2.25)]:
            grid=fig.add_gridspec(1,3,left=.07,right=.988,bottom=bottom/7.6,top=top/7.6,wspace=.34)
            axes.append([fig.add_subplot(grid[0,j]) for j in range(3)])
        for row,(exp,letter,title,y_heading,y_xlabel) in enumerate([
            ('reference_size','A','Reference-size simulation',7.35,5.28),
            ('divergence','B','Population-divergence simulation',4.95,2.88)]):
            design=DESIGNS[exp]
            coverage=perf[perf.experiment.eq(exp)&perf.metric.eq('cs_coverage')]
            assert len(coverage)==3*6*len(METHODS) and coverage.n_fits.eq(600).all()
            heading(fig,letter,title,.06,y_heading)
            for ax,h in zip(axes[row],[.001,.005,.01]):
                setup_axis(ax,rf'Coverage, $h^2={100*h:g}\%$',design['values'],oracle=True)
                for method in METHODS:
                    g=coverage[coverage.h2.eq(h)&coverage.method.eq(method)].set_index('panel').loc[design['panels']]
                    curve(ax,np.arange(len(g)),g,method)
                ax.set_ylim(0,1.035);ax.set_yticks([0,.25,.5,.75,1])
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.axhline(.95,color='#858585',ls=(0,(1,2)),lw=.75,zorder=1)
            fig.text(center(axes[row]),y_xlabel/7.6,design['xlabel'],ha='center',fontsize=7.3)

        runtime=comp[comp.metric.eq('runtime_seconds')&comp.experiment.isin(experiments)]
        runtime_ylim=(min(1,10**np.floor(np.log10(runtime.lower.min()))),
                      max(200,np.ceil(runtime.upper.max()/100)*100))
        for ax,exp,letter,title in zip(axes[2][:2],experiments,['C1','C2'],
                                      ['Runtime: reference size','Runtime: divergence']):
            design=DESIGNS[exp];times=runtime[runtime.experiment.eq(exp)]
            assert len(times)==6*len(METHODS) and times.n_fits.eq(1800).all()
            heading(fig,letter,title,ax.get_position().x0-.01,2.55)
            setup_axis(ax,'',design['values'],oracle=True)
            for method in METHODS:
                g=times[times.method.eq(method)].set_index('panel').loc[design['panels']]
                curve(ax,np.arange(len(g)),g,method)
            ax.set_xlabel(design['xlabel'])
            ax.set_yscale('log');ax.set_ylabel('Seconds');ax.set_ylim(runtime_ylim)
            ax.set_yticks([1,10,100],labels=['1','10','100'])
            ax.yaxis.set_minor_locator(NullLocator())
        hist_ax=axes[2][2]
        heading(fig,'C3','Paired CS sizes',hist_ax.get_position().x0-.01,2.55)
        paired_size_bars(hist_ax,hist,len(pairs),hist.to_numpy().max()*1.5,legend=True,show_count=False)
        handles=[Line2D([0],[0],label=LABELS[m],**style(m)) for m in METHODS]
        handles.append(Line2D([0],[0],color='#858585',lw=.75,ls=(0,(1,2)),label='95% target'))
        fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.008),ncol=4,
                   frameon=False,fontsize=6.6,columnspacing=1.2,handlelength=1.8)
        stem='Figure3-coverage-runtime-paired-CS-v9'
        save(fig,stem+'-susieRobust9015')
        (ROOT/'tex/figures'/(stem+'.pdf')).write_bytes((OUT/(stem+'-susieRobust9015.pdf')).read_bytes())

    if only_main:
        print('Updated main Figure 3; SI histograms unchanged.')
        return
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.0))
    fig.subplots_adjust(left=.085,right=.985,bottom=.24,top=.78,wspace=.34)
    ymax=max(results[exp][1].to_numpy().max() for exp in experiments)*1.25
    for ax,exp,letter,title in zip(axes,experiments,['A','B'],
        ['Reference-size simulation','Population-divergence simulation']):
        heading(fig,letter,title,ax.get_position().x0-.01,2.68)
        paired_size_bars(ax,results[exp][1],len(results[exp][0]),ymax)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.52,.015),ncol=2,
               frameon=False,fontsize=7,handlelength=1.3,columnspacing=2)
    stem='paired-CS-size-by-experiment-v9'
    save(fig,stem+'-susieRobust9015')
    (ROOT/'tex/figures'/(stem+'.pdf')).write_bytes((OUT/(stem+'-susieRobust9015.pdf')).read_bytes())
    print(hist.to_string());print(json.dumps({k:v for k,v in details.items() if k!='per_experiment'},indent=2))


def figure_by_h2(experiment):
    table=pd.read_csv(OUT/'performance_by_h2.csv')
    perf=table[table.experiment.eq(experiment)]
    assert len(perf)==324 and perf.n_fits.eq(600).all() and perf.n_loci.eq(30).all()
    setup_style()
    fig,axes=plt.subplots(3,3,figsize=(7.2,6.6))
    fig.subplots_adjust(left=.085,right=.985,top=.895,bottom=.145,hspace=.46,wspace=.30)
    title='Reference-size simulation' if experiment=='reference_size' else 'Population-divergence simulation'
    fig.suptitle(title,fontsize=10,fontweight='bold',y=.985)
    fig.text(.5,.95,'30 loci; 600 association datasets per heritability; pooled causal counts',
             ha='center',fontsize=7.4)
    d=DESIGNS[experiment];xp=np.arange(len(d['panels']));plotted=0
    for col,h in enumerate([.001,.005,.01]):
        sub=perf[perf.h2.eq(h)]
        for row,(metric,ylabel) in enumerate([('cs_coverage','Coverage'),('cs_power','Power'),('n_cs','Number of reported CSs')]):
            ax=axes[row,col]
            setup_axis(ax,rf'$h^2={100*h:g}\%$' if row==0 else '',d['values'],oracle=True)
            for m in METHODS:
                g=sub[sub.method.eq(m)&sub.metric.eq(metric)].set_index('panel').loc[d['panels']]
                curve(ax,xp,g,m);plotted+=len(g)
                if m=='RSS':
                    ax.axhline(g.loc['in_sample','estimate'],color='#444444',ls=(0,(4,2)),lw=.7,zorder=1)
            if col==0:ax.set_ylabel(ylabel,fontsize=8,labelpad=5)
            # Use identical per-heritability scales in both experiments.
            values=table[table.h2.eq(h)&table.metric.eq(metric)]
            if metric=='cs_coverage':
                ax.set_ylim(0,1.035);ax.set_yticks([0,.25,.5,.75,1])
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.axhline(.95,color='#858585',ls=(0,(1,2)),lw=.75,zorder=1)
            elif metric=='cs_power':
                lower=max(0,np.floor((values.lower.min()-.02)*10)/10)
                upper=min(1,np.ceil((values.upper.max()+.02)*10)/10)
                power_axis(ax,lower,upper)
            else:
                ax.set_ylim(0,np.ceil(values.upper.max()+.05))
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=True))
    assert plotted==len(perf)
    fig.supxlabel(d['xlabel'],fontsize=8,y=.070)
    handles=[Line2D([0],[0],label=LABELS[m],**style(m)) for m in METHODS]
    handles.extend([Line2D([0],[0],color='#444444',lw=.7,ls=(0,(4,2)),label='RSS (in-sample LD)'),
                    Line2D([0],[0],color='#858585',lw=.75,ls=(0,(1,2)),label='95% target')])
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.015),ncol=6,frameon=False,
               fontsize=6.7,columnspacing=1,handlelength=1.7,handletextpad=.4)
    stem='Performance-reference-size-by-h2-v9-susieRobust9015' if experiment=='reference_size' else 'Performance-divergence-by-h2-v9-susieRobust9015'
    save(fig,stem)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--figure2-only',action='store_true',help='Update only Figure 2 using audited cached v9 parameters')
    group.add_argument('--figure3-only',action='store_true',help='Update combined Figure 3 and the separate CS-size histograms in SI')
    group.add_argument('--figure3-main-only',action='store_true',help='Update main Figure 3 without regenerating the SI histograms')
    group.add_argument('--paired-cs-si-only',action='store_true',help='Update only the separate CS-size histograms in SI')
    args=parser.parse_args()
    if args.figure3_only or args.figure3_main_only or args.paired_cs_si_only:
        figure3(pd.read_csv(OUT/'performance_by_h2.csv'),pd.read_csv(OUT/'fallback_runtime.csv'),only_si=args.paired_cs_si_only,only_main=args.figure3_main_only)
    else:
        if not args.figure2_only:
            perf,comp=summaries()
        ser_summaries()
        figure1()
        if not args.figure2_only:
            figure3(perf,comp)
    # Heritability-specific supplements can be regenerated with figure_by_h2().
    print('Completed v9 simulation figure previews:',OUT)


