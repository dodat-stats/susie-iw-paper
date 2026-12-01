"""S2.1 figures from completed fits; no model fitting or archive mutation.

Run with python figures.py --report-dir RESULTS_REPORT_DIRECTORY.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

import argparse
from common import config
parser=argparse.ArgumentParser();parser.add_argument('--report-dir',type=Path,required=True)
OUT=parser.parse_args().report_dir
cfg=config();n_regions=cfg['simulation']['n_regions'];n_draws=cfg['simulation']['n_draws']
METHODS = ['RSS', 'IW', 'RSparsePro', 'RSparsePro relaxed']
LABELS = ['SuSiE-RSS', 'SuSiE-IW', 'RSparsePro', 'RSparsePro relaxed']
COLORS = ['#D55E00', '#0072B2', '#8C6BB1', '#009E73']
MARKERS = ['*', 'o', 'D', 's']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.titlesize': 11, 'axes.linewidth': .6,
                     'axes.edgecolor': '#666666', 'xtick.major.width': .6,
                     'ytick.major.width': .6, 'pdf.fonttype': 42,
                     'ps.fonttype': 42})
fits = pd.read_csv(OUT / 'all_fits.csv')
assert fits.scored.all()


def style(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='#e6eaf0', lw=.6)
    ax.set_axisbelow(True)


def save(fig, stem):
    for ext in ['pdf', 'png']:
        path = OUT / f'{stem}.{ext}'
        fig.savefig(path, dpi=220, facecolor='white')
    plt.close(fig)


# Twenty independent loci; pool counts across five draws at each causal count.
oracle = fits[fits.design.isin(['low', 'correlated'])]
assert (oracle.groupby(['design', 'L_true', 'method', 'region']).size() == n_draws).all()
per_locus = oracle.groupby(['design', 'method', 'region']).agg(
    captured=('covered_causal', 'sum'), causal_total=('L_true', 'sum'),
    covered_sets=('covered_cs', 'sum'), reported_sets=('n_cs', 'sum'),
    n_draws=('task', 'size')).reset_index()
assert (per_locus.n_draws == 2*n_draws).all() and (per_locus.causal_total == 5*n_draws).all()
per_locus['power'] = per_locus.captured / per_locus.causal_total
per_locus['coverage'] = per_locus.covered_sets / per_locus.reported_sets.replace(0,np.nan)
per_locus.to_csv(OUT / 'manuscript_oracle_locus_metrics.csv', index=False)
fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.2), sharey=True)
fig.subplots_adjust(left=.08, right=.985, bottom=.085, top=.87,
                    wspace=.16, hspace=.62)
for row, design in enumerate(['low', 'correlated']):
    for col, (metric, title) in enumerate([('coverage', 'CS coverage'),
                                           ('power', 'Causal power')]):
        ax = axes[row, col]
        style(ax)
        if metric == 'coverage':
            ax.axhline(.95, color='#777777', ls=':', lw=1)
        for k, (method, color) in enumerate(zip(METHODS, COLORS)):
            g = per_locus[(per_locus.design == design) &
                          (per_locus.method == method)].sort_values('region')
            assert len(g) == n_regions
            values = g[metric].dropna().to_numpy()
            if not len(values):
                ax.text(k,.05,'No CS',ha='center',fontsize=8)
                continue
            ax.boxplot([values], positions=[k], widths=.53, patch_artist=True,
                       showfliers=False, whis=1.5,
                       boxprops={'facecolor': color+'28', 'edgecolor': color},
                       medianprops={'color': color, 'linewidth': 1.8},
                       whiskerprops={'color': color}, capprops={'color': color})
        ax.set_xticks(range(4), ['SuSiE-RSS', 'SuSiE-IW', 'RSparsePro', 'Relaxed\nRSparsePro'])
        ax.set_xlim(-.65,3.65)
        ax.tick_params(axis='x', labelsize=9, length=0, pad=7)
        ax.set_ylim(-.035, 1.045)
        ax.set_yticks(np.arange(0, 1.01, .25))
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_title(title, pad=10)
        ax.text(-.12, 1.04, f'{"AB"[row]}{col+1}', transform=ax.transAxes,
                fontweight='bold', fontsize=13)
# Anchor both row headings to the panels with identical vertical spacing.
for row, heading in enumerate([
        r'$\mathbf{A}$   All causal pairs $|r|<0.2$',
        r'$\mathbf{B}$   Correlated causals: $0.2<\max |r|<0.5$']):
    bounds = axes[row, 0].get_position()
    fig.text(bounds.x0, bounds.y1 + .065, heading, fontsize=12, va='bottom')
save(fig, 'RSparsePro-oracle-boxplots')

# Shared performance/fallback rendering for SI Experiment 2.
from mismatch_figure import render
render(OUT,cfg)
