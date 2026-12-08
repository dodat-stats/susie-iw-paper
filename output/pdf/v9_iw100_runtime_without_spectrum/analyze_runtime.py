"""Compare recorded v9 RSS and IW100 times, subtracting spectral preparation.

The exported spectrum_elapsed_seconds includes eigen(), validation of the
eigenvalues, and projection of v. It is not an eigen-only timer. The corrected
time is therefore a lower bound for runtime after removing only eigen().
No models are refitted and no manuscript files are changed.
"""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
sys.path.insert(0, str(ROOT / "output/pdf/v9_manuscript_figures"))
from plot_figures import DESIGNS, bootstrap

TIMES = ["rss_seconds", "iw100_seconds", "spectral_setup_seconds", "adjusted_seconds"]


def summary(g, exp, panel, regions, weights):
    assert not g[TIMES].isna().any().any()
    sums = g.groupby("region")[TIMES].sum().reindex(regions, fill_value=0)
    counts = g.groupby("region").size().reindex(regions, fill_value=0)
    denominators = np.sum(weights * counts.to_numpy()[None, :], axis=1)
    assert (denominators > 0).all()
    draws = np.sum(weights[:, :, None] * sums.to_numpy()[None, :, :], axis=1) / denominators[:, None]
    assert np.isfinite(draws).all()
    row = dict(experiment=exp, panel=panel, n_datasets=len(g), n_loci=g.region.nunique(),
               rss_nonconverged=int(g.status_rss.eq("nonconverged").sum()))
    for i, col in enumerate(TIMES):
        lo, hi = np.quantile(draws[:, i], [.025, .975])
        row.update({col: g[col].mean(), col+"_lower": lo, col+"_upper": hi,
                    col+"_median": g[col].median()})
    ratios = draws[:, 3] / draws[:, 0]
    row.update(adjusted_to_rss_ratio=g.adjusted_seconds.mean()/g.rss_seconds.mean(),
               ratio_lower=np.quantile(ratios, .025), ratio_upper=np.quantile(ratios, .975),
               median_paired_ratio=(g.adjusted_seconds/g.rss_seconds).median(),
               fraction_adjusted_faster_than_rss=(g.adjusted_seconds<g.rss_seconds).mean(),
               spectrum_fraction_of_iw100=g.spectral_setup_seconds.sum()/g.iw100_seconds.sum())
    return row


def main():
    rows, sources = [], {}
    for exp, design in DESIGNS.items():
        path = ROOT / "rcc/v9-results" / exp / "report/fit_metrics.csv"
        sources[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        f = pd.read_csv(path, low_memory=False)
        iw, rss = f[f.method.eq("IW100")], f[f.method.eq("RSS")]
        keys = ["experiment", "task", "region", "length_mb", "draw", "L_true", "h2", "panel"]
        d = iw.merge(rss, on=keys, suffixes=("_iw", "_rss"), validate="one_to_one")
        assert len(d) == 10800 and d.groupby("panel").size().eq(1800).all()
        assert d.scored_iw.eq(True).all() and d.scored_rss.eq(True).all()
        assert d.status_iw.eq("converged").all()
        d["iw100_seconds"] = d.elapsed_seconds_iw
        d["rss_seconds"] = d.elapsed_seconds_rss
        d["spectral_setup_seconds"] = d.spectrum_elapsed_seconds_iw
        d["adjusted_seconds"] = d.iw100_seconds - d.spectral_setup_seconds
        assert d[TIMES].gt(0).all().all()
        # Reproduce the arithmetic mean runtimes plotted in Figure 3.
        saved = pd.read_csv(path.parent / "fallback_runtime_nonconvergence.csv")
        for panel, g in d.groupby("panel"):
            for method, col in [("RSS", "rss_seconds"), ("IW100", "iw100_seconds")]:
                old = saved[saved.panel.eq(panel) & saved.method.eq(method) & saved.metric.eq("runtime_seconds")]
                assert len(old) == 1
                np.testing.assert_allclose(g[col].mean(), old.estimate.iloc[0], atol=1e-12)
        regions, weights = bootstrap(d, exp)
        for panel in design["panels"]:
            rows.append(summary(d[d.panel.eq(panel)], exp, panel, regions, weights))
        rows.append(summary(d, exp, "all_conditions", regions, weights))
        rows.append(summary(d[d.panel.ne("in_sample")], exp, "reference_panels_only", regions, weights))
        rows.append(summary(d[d.status_rss.eq("converged")], exp, "RSS_converged_only", regions, weights))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "runtime_summary.csv", index=False)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6})
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.7), sharey=True)
    fig.subplots_adjust(left=.08, right=.985, bottom=.29, top=.89, wspace=.16)
    curves = [("rss_seconds", "RSS", "#D55E00", "s", "-"),
              ("iw100_seconds", "IW100: total", "#009E73", "o", "-"),
              ("adjusted_seconds", "IW100 minus eigendecomposition", "#009E73", "o", "--")]
    for ax, (exp, design) in zip(axs, DESIGNS.items()):
        g = table[table.experiment.eq(exp)].set_index("panel").loc[design["panels"]]
        x = np.arange(6)
        for col, label, color, marker, ls in curves:
            lo, hi = g[col+"_lower"], g[col+"_upper"]
            ax.errorbar(x, (lo+hi)/2, yerr=(hi-lo)/2, fmt="none", ecolor=color,
                        elinewidth=.65, capsize=2, alpha=.5)
            ax.plot(x, g[col], color=color, marker=marker, ls=ls, lw=1.5, ms=4,
                    markerfacecolor="white" if marker=="o" else color)
        ax.set_title("Reference-size experiment" if exp=="reference_size" else "Population-divergence experiment", fontsize=10)
        ax.text(-.14, 1.07, "A" if exp=="reference_size" else "B",
                transform=ax.transAxes, fontsize=11, fontweight="bold")
        labels = ["In-sample"] + [f"{v/1000:g}k" if exp=="reference_size" and v>=1000 else str(v) for v in design["values"]]
        ax.set_xticks(x, labels, rotation=25, ha="right", rotation_mode="anchor")
        ax.set_xlabel(design["xlabel"], labelpad=5)
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color="#eeeeee", lw=.55)
        ax.set_axisbelow(True)
    axs[0].set_ylabel("Mean runtime (seconds)")
    handles=[Line2D([],[],label=label,color=color,marker=marker,ls=ls,lw=1.5,ms=4,
                    markerfacecolor="white" if marker=="o" else color)
             for _,label,color,marker,ls in curves]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.52,.015),ncol=3,frameon=False,fontsize=8.5)
    for extension in ["pdf", "png"]:
        fig.savefig(OUT / f"IW100-runtime-eigendecomposition-v9.{extension}",
                    dpi=220, facecolor="white")
    # Keep the original preview path synchronized with the supplementary version.
    fig.savefig(OUT / "iw100-runtime-without-spectral-setup.png", dpi=220, facecolor="white")
    plt.close(fig)
    (OUT / "audit.json").write_text(json.dumps(dict(
        source_sha256=sources, subtraction="elapsed_seconds - spectrum_elapsed_seconds",
        caveat="Exported spectrum timer includes eigen(), eigenvalue validation and projection of v; eigen-only timing is retained in original result.rds files, which are absent from the downloaded reports.",
        estimand="Arithmetic mean, matching Figure 3; ratio is ratio of means, not mean of ratios",
        inclusion="All valid fits, including nonconverged RSS; same matched datasets for both methods",
        intervals="5,000 paired locus-bootstrap resamples within locus-length strata",
        validation="Full RSS and IW100 runtime means match the original Figure 3 inputs"
    ),indent=2)+"\n")
    cols=["experiment","panel","rss_seconds","iw100_seconds","spectral_setup_seconds","adjusted_seconds","adjusted_to_rss_ratio","ratio_lower","ratio_upper"]
    print(table[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
