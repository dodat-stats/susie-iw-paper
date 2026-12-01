"""Audit v9 QC add-on reports and update supplementary performance/flag figures.

Read the compact downloaded ZIP directly. No fitting or LD regeneration.
"""
from pathlib import Path
import hashlib
import json
import os
import shutil
import sys
import zipfile

os.environ.setdefault('MPLCONFIGDIR', '/tmp/v9-qc-si-matplotlib')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
ARCHIVE = ROOT/'rcc/v9-qc-addon-results/v9_qc_addon_results.zip'
sys.path.insert(0, str(ROOT/'output/pdf/v9_manuscript_figures'))
from plot_figures import bootstrap, audit_performance, setup_style, DESIGNS

METHODS = ['RSS', 'IW', 'DENTIST + RSS', 'DENTIST-S + RSS']
COLORS = dict(zip(METHODS, ['#D55E00', '#0072B2', '#4D4D4D', '#CC79A7']))
MARKERS = dict(zip(METHODS, ['s', 'o', 'v', '^']))
LABELS = {'RSS': 'RSS', 'IW': 'SuSiE-IW',
          'DENTIST + RSS': 'DENTIST adapter + RSS', 'DENTIST-S + RSS': 'DENTIST-S + RSS'}
HS = [.001, .005, .01]
INPUTS = {}


def frame(z, name):
    raw = z.read(name)
    INPUTS[name] = hashlib.sha256(raw).hexdigest()
    from io import BytesIO
    return pd.read_csv(BytesIO(raw), low_memory=False)


def style(method):
    return dict(color=COLORS[method], marker=MARKERS[method], lw=1.05,
                ms=3.3, markeredgewidth=.75, mfc='white' if method == 'IW' else COLORS[method],
                zorder=5 if method == 'IW' else 3)


def axis(ax, experiment, letter):
    d = DESIGNS[experiment]
    ticks = ['In-sample'] + [f'{n/1000:g}k' if experiment == 'reference_size' and n >= 1000 else str(n) for n in d['values']]
    ax.set_xticks(np.arange(len(ticks)), ticks)
    plt.setp(ax.get_xticklabels(), rotation=25, ha='right', rotation_mode='anchor')
    ax.set_xlim(-.25, len(ticks)-.75)
    ax.text(-.16, 1.12, letter, transform=ax.transAxes, weight='bold', fontsize=9, va='top')
    ax.tick_params(length=2, width=.5, pad=2)
    ax.grid(axis='y', color='#ECEEF1', lw=.4)
    ax.set_axisbelow(True)


def save(fig, stem):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        ticks = [t.get_window_extent(renderer) for t in ax.get_xticklabels() if t.get_visible()]
        assert all(a.x1 < b.x0 for a, b in zip(ticks, ticks[1:])), (stem, 'overlapping ticks')
        for leg in fig.legends:
            assert not leg.get_window_extent(renderer).overlaps(ax.xaxis.label.get_window_extent(renderer)), (stem, 'legend overlap')
    for ext in ['pdf', 'png', 'svg']:
        fig.savefig(OUT/f'{stem}.{ext}', dpi=240, facecolor='white')
    shutil.copy2(OUT/f'{stem}.pdf', ROOT/'tex/figures'/f'{stem}.pdf')
    plt.close(fig)


def draw_performance(summary, exp):
    setup_style()
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.9))
    fig.subplots_adjust(left=.09, right=.986, top=.945, bottom=.17, wspace=.34, hspace=.55)
    panels = DESIGNS[exp]['panels']
    x = np.arange(len(panels))
    for col, h in enumerate(HS):
        for row, (metric, label) in enumerate([('cs_coverage', 'Coverage'), ('cs_power', 'Power'), ('n_cs', 'Number of reported CSs')]):
            ax = axes[row, col]
            axis(ax, exp, chr(65+row*3+col))
            if row == 0: ax.set_title(rf'$h^2={100*h:g}\%$', fontsize=8.5, pad=7)
            for method in METHODS:
                g = summary[summary.h2.eq(h) & summary.metric.eq(metric) & summary.method.eq(method)].set_index('panel').loc[panels]
                lo, hi = g.lower.to_numpy(), g.upper.to_numpy()
                ax.errorbar(x, (lo+hi)/2, yerr=(hi-lo)/2, fmt='none', ecolor=COLORS[method],
                            elinewidth=.5, capsize=1, capthick=.5, alpha=.6)
                ax.plot(x, g.estimate, **style(method))
                if method == 'RSS': ax.axhline(g.loc['in_sample', 'estimate'], color='#444444', ls=(0, (4, 2)), lw=.7)
            if col == 0: ax.set_ylabel(label)
            if row == 2:
                ax.set_xlabel(DESIGNS[exp]['xlabel'], labelpad=3)
                ax.set_ylim(0, 10.3); ax.set_yticks([0, 5, 10])
            else:
                ax.set_ylim(0, 1.035); ax.set_yticks([0, .5, 1])
                ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            if row == 0: ax.axhline(.95, color='#858585', ls=(0, (1, 2)), lw=.75)
    handles = [Line2D([0], [0], label=LABELS[m], **style(m)) for m in METHODS]
    handles += [Line2D([0], [0], color='#444444', ls=(0, (4, 2)), lw=.7, label='RSS (in-sample LD)'),
                Line2D([0], [0], color='#858585', ls=(0, (1, 2)), lw=.75, label='95% target')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.54, .015), ncol=3,
               frameon=False, fontsize=6.7, columnspacing=1.2, handlelength=1.8)
    save(fig, 'reference-additional-comparisons' if exp == 'reference_size' else 'ancestry-additional-comparisons')


def summarize_flags(flags, raw, exp):
    loci = raw[['region', 'length_mb']].drop_duplicates()
    flags = flags.merge(loci, on='region', validate='many_to_one')
    regions, weights = bootstrap(flags, exp)
    rows = []
    for (h, L, panel), g in flags.groupby(['h2', 'L_true', 'panel']):
        eligible = g.slalom_eligible.eq(True)
        flagged = g.slalom_suspicious.eq(True)
        assert not (flagged & ~eligible).any()
        counts = g.assign(_den=eligible.astype(int), _num=flagged.astype(int)).groupby('region')[['_num', '_den']].sum().reindex(regions, fill_value=0)
        bn = np.sum(weights*counts._num.to_numpy()[None, :], axis=1)
        bd = np.sum(weights*counts._den.to_numpy()[None, :], axis=1)
        draws = np.divide(bn, bd, out=np.full(len(bn), np.nan), where=bd > 0)
        finite = draws[np.isfinite(draws)]
        lo, hi = np.quantile(finite, [.025, .975])
        rows.append(dict(experiment=exp, h2=h, L_true=L, panel=panel,
                         n_eligible=int(eligible.sum()), n_flagged=int(flagged.sum()),
                         estimate=flagged.sum()/eligible.sum(), lower=lo, upper=hi,
                         n_valid_bootstrap=len(finite)))
    return pd.DataFrame(rows)


def draw_flags(table):
    setup_style()
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5.1))
    fig.subplots_adjust(left=.09, right=.986, top=.94, bottom=.18, wspace=.34, hspace=.65)
    colors = ['#0072B2', '#009E73', '#E69F00', '#CC79A7']
    marks = ['o', 's', '^', 'D']
    for row, exp in enumerate(DESIGNS):
        panels = DESIGNS[exp]['panels']; x = np.arange(len(panels))
        for col, h in enumerate(HS):
            ax = axes[row, col]; axis(ax, exp, chr(65+row*3+col))
            ax.set_title(rf'$h^2={100*h:g}\%$', fontsize=8.5, pad=7)
            for L, color, mark in zip([1, 2, 3, 5], colors, marks):
                g = table[table.experiment.eq(exp) & table.h2.eq(h) & table.L_true.eq(L)].set_index('panel').loc[panels]
                ax.fill_between(x, g.lower, g.upper, color=color, alpha=.1, lw=0)
                ax.plot(x, g.estimate, color=color, marker=mark, ms=3, lw=1)
            ax.set_ylim(0, 1.035); ax.set_yticks([0, .5, 1]); ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            if col == 0: ax.set_ylabel('Flag frequency')
            ax.set_xlabel(DESIGNS[exp]['xlabel'], labelpad=3)
    handles = [Line2D([0], [0], color=c, marker=m, ms=3, lw=1, label=rf'$L_{{\mathrm{{true}}}}={L}$') for L, c, m in zip([1, 2, 3, 5], colors, marks)]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.53, .015), ncol=4, frameon=False, fontsize=7)
    save(fig, 'slalom-flag-frequencies')


def main():
    findings = {}; flag_tables = []; filtering_tables = []; summaries = []
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for exp in DESIGNS:
            prefix = exp+'/report/'
            done = json.loads(z.read(prefix+'completion.json'))
            raw = frame(z, prefix+'combined_fit_metrics.csv')
            addon = frame(z, prefix+'fit_metrics.csv')
            keys = frame(z, prefix+'combined_matched_datasets.csv')
            summary = frame(z, prefix+'combined_performance_by_h2.csv')
            flags = frame(z, prefix+'slalom_locus_flags.csv')
            identity = frame(z, prefix+'dataset_identity.csv')
            assert len(identity) == 30 and identity.exact_match.eq(True).all()
            assert done['complete'] and done['saved'] == done['expected'] == len(addon) == 21600
            assert addon.status.eq('error').sum() == (1 if exp == 'reference_size' else 0)
            baseline = pd.read_csv(ROOT/'rcc/v9-results'/exp/'report/fit_metrics.csv', low_memory=False)
            cols = ['task','h2','panel','method','status','n_cs','covered_cs','covered_causal','L_true']
            old = raw[~raw.method.isin(['DENTIST + RSS', 'DENTIST-S + RSS'])]
            order = ['task','h2','panel','method']
            pd.testing.assert_frame_equal(old[cols].sort_values(order).reset_index(drop=True),
                                          baseline[cols].sort_values(order).reset_index(drop=True), check_dtype=False)
            cohort = raw.merge(keys, on=['task','h2'], validate='many_to_one')
            assert cohort.scored.eq(True).all()
            assert len(keys) == (1799 if exp == 'reference_size' else 1800)
            assert cohort.groupby(['task','h2']).size().eq(6*8).all()
            regions, weights = bootstrap(cohort, exp)
            chosen = cohort[cohort.method.isin(METHODS)]
            use = summary[summary.method.isin(METHODS) & summary.metric.isin(['cs_coverage','cs_power','n_cs'])]
            audit_performance(chosen, use, ['h2','panel','method'], regions, weights)
            draw_performance(use, exp)
            summaries.append(use.assign(experiment=exp))
            flag_table = summarize_flags(flags, raw, exp)
            saved_flags = frame(z, prefix+'slalom_flag_summary.csv')
            join = flag_table.merge(saved_flags, on=['h2','L_true','panel'], suffixes=('', '_saved'), validate='one_to_one')
            assert join.n_eligible.eq(join.n_eligible_saved).all() and join.n_flagged.eq(join.n_flagged_saved).all()
            np.testing.assert_allclose(join.estimate, join.flag_rate, atol=1e-14)
            flag_tables.append(flag_table)
            filtering = cohort[cohort.method.isin(['DENTIST + RSS','DENTIST-S + RSS'])].groupby(['h2','panel','method'])[['qc_causal_removed','n_causal_available','qc_n_removed']].sum().reset_index()
            filtering['fraction_causal_removed'] = filtering.qc_causal_removed/filtering.n_causal_available
            filtering_tables.append(filtering.assign(experiment=exp))
            errors = addon[addon.status.eq('error')][['task','region','draw','L_true','h2','panel','method','elapsed_seconds','warnings','error']]
            findings[exp] = dict(completion=done, exact_LD_regions=30, all_original_baseline_counts_match=True,
                flags=dict(planned=len(flags), observed=int(flags.slalom_eligible.notna().sum()),
                           eligible=int(flags.slalom_eligible.eq(True).sum()), flagged=int(flags.slalom_suspicious.eq(True).sum())),
                errors=errors.to_dict('records'))
    flags = pd.concat(flag_tables, ignore_index=True); flags.to_csv(OUT/'slalom_flag_intervals.csv', index=False)
    draw_flags(flags)
    pd.concat(summaries, ignore_index=True).to_csv(OUT/'performance_by_h2.csv', index=False)
    pd.concat(filtering_tables, ignore_index=True).to_csv(OUT/'causal_filtering_matched.csv', index=False)
    provenance = dict(source=str(ARCHIVE.relative_to(ROOT)), sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
                      members=INPUTS, findings=findings, figure_methods=METHODS,
                      performance='pooled Coverage, pooled distinct causal SNP power; complete paired trajectories',
                      intervals='5000 paired locus-bootstrap resamples stratified by length',
                      flag_cohort='all observed eligible dataset-panel records; omit missing/ineligible flags only',
                      new_fits_run=False, tick_and_legend_overlap_checks_passed=True)
    (OUT/'validation.json').write_text(json.dumps(provenance, indent=2)+'\n')
    print(json.dumps(findings, indent=2))


if __name__ == '__main__': main()
