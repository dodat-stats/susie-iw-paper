"""Render real-data silver-standard summaries; run after calculate_real_data.R."""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, MaxNLocator

parser = argparse.ArgumentParser()
parser.add_argument('--project', type=Path, default=Path.cwd())
args = parser.parse_args()
root = args.project.resolve()
out = root / 'output/pdf/ldl_simulation_matched_update'
summary = pd.read_csv(out / 'pooled_summary.tsv', sep='\t')
methods = ['RSS', 'IW', 'RSparsePro']
colors = {'RSS': '#D55E00', 'IW': '#0072B2', 'RSparsePro': '#8C6BB1'}
markers = {'RSS': 's', 'IW': 'o', 'RSparsePro': 'D'}
labels = {'RSS': 'SuSiE-RSS', 'IW': 'SuSiE-IW', 'RSparsePro': 'RSparsePro'}
conditions = ['in_sample', '5000', '1500', '500']
metrics = ['mean_cs', 'coverage', 'signal_recovery']
titles = ['Number of reported CSs', 'Silver-standard coverage', 'Silver-standard power']
ylabels = ['Number of reported CSs', 'Expected supported CS fraction', 'Expected recovered effect fraction']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.labelsize': 10, 'axes.titlesize': 11,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.linewidth': .7, 'pdf.fonttype': 42, 'ps.fonttype': 42})


def style(method):
    return dict(color=colors[method], marker=markers[method], linewidth=1.35,
                markersize=5,
                markerfacecolor='white' if method == 'IW' else colors[method],
                markeredgewidth=1, zorder=5 if method == 'IW' else 4)


def panel(ax, group, metric, title):
    table = summary[(summary.group == group) & (summary.metric == metric)]
    for k, method in enumerate(methods):
        d = table[table.method == method].set_index('condition').loc[conditions]
        x = np.arange(4) + (k-1)*.045
        # Draw intervals independently of the point, allowing nonsymmetric CIs.
        lo, hi = d.lower.to_numpy(), d.upper.to_numpy()
        ax.errorbar(x, (lo+hi)/2, yerr=(hi-lo)/2, fmt='none',
                    ecolor=colors[method], elinewidth=.85, capsize=2.3,
                    capthick=.85, alpha=.65, zorder=2)
        ax.plot(x, d.estimate, **style(method))
    ax.set_title(title, loc='left', fontweight='bold', pad=11)
    ax.set_xticks(range(4), ['In-sample', '5,000', '1,500', '500'])
    ax.set_xlim(-.23, 3.23)
    ax.set_xlabel('LD reference sample size', labelpad=8)
    ax.grid(axis='y', color='#E7E7E7', linewidth=.6, zorder=0)
    ax.set_axisbelow(True)
    ax.set_ylabel(ylabels[metrics.index(metric)], labelpad=8)
    if metric == 'mean_cs':
        ax.set_ylim(0, max(2.1, table.upper.max()*1.12))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    else:
        ax.set_ylim(0, 1.055)
        ax.set_yticks(np.arange(0, 1.01, .2))
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        if metric == 'coverage':
            ax.axhline(.95, color='#555555', linestyle=(0, (2, 3)), linewidth=.8, zorder=1)


def legend(fig, y):
    handles = [Line2D([], [], label=labels[m], **style(m)) for m in methods]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, y),
               ncol=3, frameon=False, handlelength=2.8, columnspacing=3, fontsize=10.5)


fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.5))
fig.subplots_adjust(left=.075, right=.985, top=.91, bottom=.135, wspace=.36, hspace=.64)
for row, group in enumerate(['single', 'multiple']):
    for col, metric in enumerate(metrics):
        panel(axs[row, col], group, metric, f'{"AB"[row]}{col+1}  {titles[col]}')
fig.text(.075, .974, 'One in-sample RSS credible set (11 loci)', weight='bold', fontsize=12)
fig.text(.075, .522, 'Multiple in-sample RSS credible sets (7 loci)', weight='bold', fontsize=12)
legend(fig, .018)
name = 'LDL-silver-standard-by-signal-count'
for extension in ['pdf', 'png', 'svg']:
    fig.savefig(out / f'{name}.{extension}', dpi=220, facecolor='white')
plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.1))
fig.subplots_adjust(left=.075, right=.985, top=.80, bottom=.25, wspace=.36)
for col, metric in enumerate(metrics):
    panel(axs[col], 'all_supported', metric, f'{"ABC"[col]}  {titles[col]}')
fig.text(.075, .95, 'All loci with at least one in-sample RSS credible set (18 loci)',
         weight='bold', fontsize=12)
legend(fig, .015)
name = 'LDL-silver-standard-pooled'
for extension in ['pdf', 'png', 'svg']:
    fig.savefig(out / f'{name}.{extension}', dpi=220, facecolor='white')
plt.close(fig)


import shutil
shutil.copy2(out/'LDL-silver-standard-by-signal-count.pdf',root/'tex/figures/LDL-silver-standard-by-signal-count.pdf')
