"""Rebuild the SI comparison from the verified compact RCC export.

Run with experiments/17-rsparsepro-si-study/.venv/bin/python from the project root.
Preserves native credible sets and includes every planned fit. Bootstrap units
are loci, with all five draws retained together and identical resamples across
methods, LD settings, and endpoints. No fitting or source-bundle edits occur.
"""
from pathlib import Path
import ast
import hashlib
import json
import shutil
import zipfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
SOURCE = ROOT / 'rcc/finimom-s21-v9-results'
REPORT = SOURCE / 'report'
PANELS = ['in_sample', 'ref_5000', 'ref_2500', 'ref_1000', 'ref_500', 'ref_250']
METHODS = ['RSS', 'IW', 'CARMA', 'CARMA_SuSiE', 'FiniMOM']
LABELS = ['SuSiE-RSS', 'SuSiE-IW', 'CARMA', 'CARMA → SuSiE', 'FiniMOM']
# RSS/IW match output/pdf/v9_manuscript_figures/plot_figures.py.
# Softer colors and distinct P/X/h markers separate the added methods.
# CARMA -> SuSiE also uses a dashed line to distinguish overlapping curves.
MAIN_MARKER_SCALE = 11.6 / 7.2  # Both PDFs are included at the same text width.
STYLES = {
    'RSS': dict(color='#D55E00', marker='s', mfc='#D55E00',
                ms=3.3 * MAIN_MARKER_SCALE, markeredgewidth=.75 * MAIN_MARKER_SCALE),
    'IW': dict(color='#0072B2', marker='o', mfc='white',
               ms=3.0 * MAIN_MARKER_SCALE, markeredgewidth=.75 * MAIN_MARKER_SCALE),
    'CARMA': dict(color='#9B7BC2', marker='P', mfc='#9B7BC2', ms=5.2),
    'CARMA_SuSiE': dict(color='#E582A4', marker='X', mfc='#E582A4', ms=5.0, ls='--'),
    'FiniMOM': dict(color='#58AD91', marker='h', mfc='#58AD91', ms=5.2),
}

archive = SOURCE / 'finimom_addon_results.zip'
digest = hashlib.sha256(archive.read_bytes()).hexdigest()
assert digest == archive.with_suffix('.zip.sha256').read_text().split()[0]
with zipfile.ZipFile(archive) as z:
    for name in z.namelist():
        assert (SOURCE / name).read_bytes() == z.read(name), name
completion = json.loads((REPORT / 'completion.json').read_text())
assert completion['complete'] and completion['valid_finimom'] == 600
df = pd.read_csv(REPORT / 'all_fits.csv')
assert len(df) == 3000 and df.scored.eq(True).all()
assert not df.duplicated(['task', 'panel', 'method']).any()
assert set(df.method) == set(METHODS) and set(df.panel) == set(PANELS)
assert df.groupby(['panel', 'method']).size().eq(100).all()
assert df.groupby(['panel', 'method', 'region']).size().eq(5).all()
assert df.L_true.eq(3).all() and df.N.eq(200000).all() and df.h2.eq(.005).all()
cohort = set(map(tuple, df[df.method.eq('RSS')][['task', 'panel', 'region', 'draw']].to_numpy()))
for method in METHODS:
    assert set(map(tuple, df[df.method.eq(method)][['task', 'panel', 'region', 'draw']].to_numpy())) == cohort
# Audit native FiniMOM set counts and captured causal variants independently
# from the exported membership records, including fits reporting zero sets.
sets = pd.read_csv(REPORT / 'finimom_credible_sets.csv')
groups = {key: group for key, group in sets.groupby(['task', 'panel'])}
for row in df[df.method.eq('FiniMOM')].itertuples():
    group = groups.get((row.task, row.panel))
    hits = [] if group is None else [set(ast.literal_eval(s)) for s in group.causal_indices]
    assert row.n_cs == len(hits)
    assert row.covered_cs == sum(bool(s) for s in hits)
    assert row.covered_causal == len(set().union(*hits))
regions = np.sort(df.region.unique())
assert len(regions) == 20
cfg = json.loads((REPORT / 'provenance.json').read_text())['settings']['reporting']
weights = np.random.default_rng(cfg['bootstrap_seed']).multinomial(
    len(regions), np.full(len(regions), 1 / len(regions)), size=cfg['bootstrap_replicates'])

def ratio_interval(numerator, denominator):
    x, y = np.asarray(numerator), np.asarray(denominator)
    nd = (weights * x[None, :]).sum(axis=1)
    dd = (weights * y[None, :]).sum(axis=1)
    draws = np.divide(nd, dd, out=np.full(len(weights), np.nan), where=dd > 0)
    lo, hi = np.nanquantile(draws, [.025, .975])
    return x.sum() / y.sum(), lo, hi

rows = []
for (panel, method), group in df.groupby(['panel', 'method']):
    by = group.groupby('region').agg(n_cs=('n_cs', 'sum'), covered_cs=('covered_cs', 'sum'),
        covered_causal=('covered_causal', 'sum'), causal_total=('L_true', 'sum'),
        seconds=('elapsed_seconds', 'sum'), n=('task', 'size')).reindex(regions)
    assert not by.isna().any().any()
    row = dict(panel=panel, method=method, n_fits=len(group), n_loci=len(regions))
    for metric, num, den in [('mean_cs', 'n_cs', 'n'), ('coverage', 'covered_cs', 'n_cs'),
                             ('power', 'covered_causal', 'causal_total'), ('mean_seconds', 'seconds', 'n')]:
        for suffix, value in zip(['', '_lo', '_hi'], ratio_interval(by[num], by[den])):
            row[metric + suffix] = value
    rows.append(row)
summary = pd.DataFrame(rows)
original = pd.read_csv(REPORT / 'comparison_summary.csv').set_index(['panel', 'method'])
rebuilt = summary.set_index(['panel', 'method'])
for col in rebuilt.columns:
    np.testing.assert_allclose(rebuilt[col], original.loc[rebuilt.index, col], rtol=1e-12, atol=1e-12)
summary.to_csv(OUT / 'comparison_summary.csv', index=False)

carma = df[df.method.eq('CARMA')].copy()
assert carma.removed_count.notna().all() and carma.removed_count.ge(0).all()
assert carma.removed_count.eq(np.floor(carma.removed_count)).all()
assert carma.removed_count.le(carma.p).all()
# Cross-check the count against the original export's individual SNP records.
flags = pd.read_csv(ROOT / 'rcc/carma-s21-v9-results/reference_size/report/carma_outlier_indices.csv')
assert not flags.duplicated(['task', 'panel', 'study_variant_index']).any()
flag_counts = flags.groupby(['task', 'panel']).size()
for row in carma.itertuples():
    assert row.removed_count == flag_counts.get((row.task, row.panel), 0)
downstream = df[df.method.eq('CARMA_SuSiE')].set_index(['task', 'panel'])
np.testing.assert_array_equal(carma.set_index(['task', 'panel']).removed_count,
    downstream.loc[carma.set_index(['task', 'panel']).index, 'removed_count'])
removal_rows = []
for panel in PANELS:
    group = carma[carma.panel.eq(panel)]
    by = group.groupby('region').agg(removed=('removed_count', 'sum'), n=('task', 'size')).reindex(regions)
    mean, lo, hi = ratio_interval(by.removed, by.n)
    removal_rows.append(dict(panel=panel, n_fits=len(group), mean_removed=mean,
        mean_removed_lo=lo, mean_removed_hi=hi, total_removed=int(group.removed_count.sum()),
        fits_with_removals=int(group.removed_count.gt(0).sum())))
removal = pd.DataFrame(removal_rows)
removal.to_csv(OUT / 'carma_removed_variants.csv', index=False)

plt.rcParams.update({'font.size': 10.5, 'pdf.fonttype': 42, 'axes.titlesize': 11})
fig, axes = plt.subplots(2, 3, figsize=(11.6, 6.9))
fig.subplots_adjust(left=.065, right=.985, bottom=.13, top=.94, hspace=.58, wspace=.36)
metrics = ['mean_cs', 'coverage', 'power', 'mean_seconds', 'mean_removed']
titles = ['Number of reported CSs', 'Coverage', 'Power',
          'Runtime', 'Variants removed by CARMA']
for ax, metric, title, letter in zip(axes.flat, metrics, titles, 'ABCDE'):
    if metric == 'mean_removed':
        y = removal.mean_removed.to_numpy()
        ax.errorbar(np.arange(6), y, yerr=np.maximum(0, np.vstack([
            y - removal.mean_removed_lo, removal.mean_removed_hi - y])),
            **STYLES['CARMA'], markeredgewidth=.85, lw=1.3, capsize=2, elinewidth=.8)
        ax.set_ylabel('Mean number of SNPs')
        ax.set_ylim(bottom=0)
    else:
        for k, (method, label) in enumerate(zip(METHODS, LABELS)):
            g = summary[summary.method.eq(method)].set_index('panel').reindex(PANELS)
            y = g[metric].to_numpy()
            ax.errorbar(np.arange(6) + (k - 2) * .045, y,
                yerr=np.maximum(0, np.vstack([y - g[metric + '_lo'], g[metric + '_hi'] - y])),
                label=label, **{'markeredgewidth': .85, **STYLES[method]},
                zorder=5 if method == 'IW' else 3, lw=1.15, capsize=1.8, elinewidth=.65)
        if metric in ('coverage', 'power'):
            ax.set_ylim(0, 1.035)
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        if metric == 'coverage':
            ax.axhline(.95, color='#666666', ls=':', lw=1)
        if metric == 'mean_seconds':
            ax.set_yscale('log')
            ax.set_ylabel('Mean seconds (log scale)')
        else:
            reference = summary[(summary.method == 'RSS') & (summary.panel == 'in_sample')][metric].iloc[0]
            ax.axhline(reference, color='#666666', ls='--', lw=.8)
            if metric == 'mean_cs':
                ax.set_ylim(bottom=0)
    ax.set_xticks(range(6), ['In-sample', '5,000', '2,500', '1,000', '500', '250'], rotation=30, ha='right')
    ax.set_xlabel(r'Reference size, $N_0$')
    ax.set_title(title, pad=9)
    ax.text(-.17, 1.07, letter, transform=ax.transAxes, fontweight='bold', fontsize=13)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.2)
    ax.set_axisbelow(True)
legend = axes[1, 2]
legend.axis('off')
handles, labels = axes[0, 0].get_legend_handles_labels()
legend.legend(handles, labels, loc='upper left', frameon=False, fontsize=11, labelspacing=.8)
legend.text(.03, .13, 'Gray dashed: in-sample SuSiE-RSS\nGray dotted: 95% coverage\nBars: 95% locus-bootstrap intervals',
            transform=legend.transAxes, fontsize=9, linespacing=1.6, va='top')
for ext in ['pdf', 'png']:
    path = OUT / f'CARMA-FiniMOM-comparison.{ext}'
    fig.savefig(path, dpi=240, facecolor='white')
plt.close(fig)
shutil.copy2(OUT / 'CARMA-FiniMOM-comparison.pdf', ROOT / 'tex/figures/CARMA-FiniMOM-comparison.pdf')
(OUT / 'provenance.json').write_text(json.dumps(dict(source_archive=str(archive.relative_to(ROOT)),
    source_sha256=digest, completion=completion, bootstrap=cfg, plot_styles=STYLES,
    removal_definition='Mean number of CARMA-flagged SNPs across all 100 fits per panel, including zero-removal fits; CARMA_SuSiE is not counted again.',
    validation='All 3000 planned fits scored; full paired cohort; reconstructed original metrics and intervals match downloaded summaries.'), indent=2) + '\n')
print(removal.to_string(index=False))
print('Validated 3000 fits and reproduced the downloaded performance summaries and intervals.')
print('Figure:', OUT / 'CARMA-FiniMOM-comparison.pdf')
