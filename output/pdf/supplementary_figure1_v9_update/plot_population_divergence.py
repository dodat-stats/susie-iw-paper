"""Draw the v9 demographic model from its completed-run specification.

Requires demesdraw 0.4.1 and the existing msprime/stdpopsim environment.
This only draws the demographic history; it does not simulate new data.
"""
from pathlib import Path
import hashlib
import json
import sys

import demes
import demesdraw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import msprime
import stdpopsim

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
BUNDLE = ROOT / "rcc/rcc-finemapping-v9-susieRobust9015"
source = ROOT / "rcc/v9-results/divergence/report/run_metadata.json"
saved = json.loads(source.read_text())
settings = saved["configuration"]["simulation"]
model_source = BUNDLE / "divergence_demography.py"
assert hashlib.sha256(model_source.read_bytes()).hexdigest() == saved["specification"]["files"][model_source.name]
sys.path.insert(0, str(BUNDLE))
from divergence_demography import make_demography, audit_demography

times = settings["divergence_times"]
assert times == [1, 100, 150, 200, 250]
assert settings["branch_design"] == "shared_growth"
assert msprime.__version__ == "1.3.4" and stdpopsim.__version__ == "0.3.0"
demography = make_demography(times, settings["branch_design"])
audit_demography(demography, times, settings["branch_design"])
graph = demography.to_demes()
demes.dump(graph, OUT / "population-divergence-v9.yaml")

names = ["EUR"] + [f"B_{t}" for t in times]
spacing = 650000
positions = {"AFR": -spacing, **{name: i * spacing for i, name in enumerate(names)}}
colours = {"AFR": "#999999", "EUR": "#0072B2",
           **{name: "#009E73" for name in names[1:]}}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.linewidth": .7})
fig, ax = plt.subplots(figsize=(8.1, 4.8))
fig.subplots_adjust(left=.15, right=.985, top=.91, bottom=.18)
demesdraw.tubes(graph, ax=ax, positions=positions, colours=colours,
               labels=None, max_time=400, log_time=False, seed=1)
ax.set_yscale("symlog", linthresh=1, linscale=.6, base=10)
ax.set_ylim(0, 400)
ax.set_xlim(-330000, len(times) * spacing + 330000)
ax.set_yticks([0, 1, 10, 100, 300], labels=["0 (present)", "1", "10", "100", "300"])
ax.yaxis.set_minor_locator(NullLocator())
ax.set_ylabel("Generations ago", labelpad=8)
ax.set_xticks([positions[n] for n in names],
             labels=["Study\nEUR"] + [f"Reference\n$T={t}$" for t in times])
ax.tick_params(axis="x", length=0, pad=7, labelsize=9)
ax.tick_params(axis="y", labelsize=9)
ax.set_xlabel("")
ax.grid(axis="y", color="#DDDDDD", linewidth=.5, zorder=0)
ax.set_title("Shared growth in the study and reference populations", fontsize=11, pad=12)
fig.text(.54, .035, "Tube width: diploid effective population size  |  No migration",
         ha="center", fontsize=9, color="#444444")
for ext in ["pdf", "png", "svg"]:
    fig.savefig(OUT / f"population-divergence-v9-tubes.{ext}", dpi=220,
                bbox_inches="tight", pad_inches=.06)
plt.close(fig)

metadata = dict(
    source_report=str(source.relative_to(ROOT)),
    source_report_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    demography_source_sha256=hashlib.sha256(model_source.read_bytes()).hexdigest(),
    msprime=msprime.__version__, stdpopsim=stdpopsim.__version__,
    demesdraw=demesdraw.__version__, divergence_times=times,
    study_sample_size=settings["n_gwas"],
    reference_sample_size_each=settings["n_reference"],
    present_diploid_effective_size=graph["EUR"].size_at(0),
    dtwf_generations=settings["dtwf_generations"],
    displayed_time_range=[0, 400],
    time_axis="linear from 0 to 1, logarithmic above 1",
    omitted="AFR and deeper history outside the displayed time window",
    demography_audit="passed",
)
(OUT / "figure_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(metadata, indent=2))
