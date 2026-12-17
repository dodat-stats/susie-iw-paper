# SuSiE-IW manuscript analysis code

Analysis scripts for *Powerful and calibrated fine-mapping from summary data by modeling linkage disequilibrium mismatch* (Dat Do, Peter Carbonetto and Matthew Stephens). The R package implementing SuSiE-IW is [susieRobust](https://github.com/stephenslab/susieRobust).

| Analysis | Start here |
| --- | --- |
| Reference-size and population-divergence simulations (Figures 2–3) | [Reproduce the figures from the released results](#reproduce-figures-2-and-3) or [rerun the simulations](#rerun-the-simulations). |
| Figure 1 simulated example | [Fitting](tex/figure1/prepare_three_panel_draft.R) and [drawing](tex/figure1/draw_three_panel_v6.py). The small CSVs are simulation-derived plotting inputs. From the repository root, run `python3 tex/figure1/draw_three_panel_v6.py` to redraw the figure. |
| Supplementary simulation comparisons | The sibling directories under [rcc](rcc) contain the smaller study sample, RSparsePro sensitivity, CARMA, FiniMOM, and LD-consistency analyses. |
| All of Us LDL-C fits | [Final LDL-C workflow](susieRobust-main/AoU-30-loci/54_ldl_simulation_matched). The template includes phenotype and genotype preparation routines, reference-panel construction, RSS/IW/RSparsePro workers, and reporting. |
| LDLR–SMARCA4 case study | [Thirty-draw Workbench bundle and figure commands](susieRobust-main/AoU-30-loci/55_ldlr30_sim_matched/README.md). Directory 54 includes both LDLR–SMARCA4 and APOB in the multi-locus analysis. Its separate 30-draw APOB bundle is an earlier analysis. |
| HLA | [HLA analysis](susieRobust-main/AoU-30-loci/50_ldl_hla/README.md), with the R setup, RSparsePro recovery, and purity diagnostics in adjacent directories 51–53. |
| Manuscript figures and summaries | [Simulation figures](output/pdf/v9_manuscript_figures) and [LDL-C summaries and plots](output/pdf/ldl_simulation_matched_update), including the main APOE figure. Run figure scripts from the repository root unless their instructions specify otherwise. |

## Reproduce Figures 2 and 3

The [v9 release](https://github.com/dodat-stats/susie-iw-paper/releases/tag/simulation-results-v9) contains the main simulation reports and the single-effect regression (SER) comparison. Both experiments include in-sample LD. You can redraw the figures without fitting any models or accessing RCC.

Start with a fresh checkout of the release and Python 3.12. If you already have the repository, start at the repository root and skip the first two commands.

```sh
git clone --depth 1 --branch simulation-results-v9 https://github.com/dodat-stats/susie-iw-paper.git
cd susie-iw-paper
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.2.6 pandas==2.2.3 matplotlib==3.10.3
```

Download and extract both reports. Skip this step if you already have both complete RCC exports in the directories below. Keep each ZIP, its matching checksum and the extracted files together. The plotting script verifies all three.

```sh
(
  set -eu
  base=https://github.com/dodat-stats/susie-iw-paper/releases/download/simulation-results-v9
  fetch_report() {
    mkdir -p "$1"
    (
      cd "$1"
      curl -fL --retry 3 -o "$2" "$base/$2"
      curl -fL --retry 3 -o "$2.sha256" "$base/$2.sha256"
      shasum -a 256 -c "$2.sha256"
      python -m zipfile -e "$2" .
    )
  }
  fetch_report rcc/v9-results v9_results.zip
  fetch_report rcc/v9-ser-addon-results v9_ser_addon_results.zip
)
```

Run the [plotting script](output/pdf/v9_manuscript_figures/plot_figures.py) from the repository root. It checks that the SER fits use the same simulated datasets, recomputes the summaries and draws both figures.

```sh
mkdir -p tex/figures
python output/pdf/v9_manuscript_figures/plot_figures.py
```

The PDFs and their PNG and SVG versions are in `output/pdf/v9_manuscript_figures/`.

* Figure 2 — `Figure2-combined-mismatch-v9-susieRobust9015.pdf`
* Figure 3 — `Figure3-coverage-runtime-paired-CS-v9-susieRobust9015.pdf`

### Read the simulation results

In each export, open `reference_size/report/` or `divergence/report/`. The main export contains six methods. In the SER export, `combined_fit_metrics.csv` already includes all seven methods, with one row per fit. Use `combined_performance_pooled.csv` for the pooled performance estimates or `combined_credible_sets.csv` for individual sets. For reported sets, keep only rows where `retained` is true.

For example, this R code computes pooled coverage and power for RSS and SuSiE-IW with a reference panel of 500 individuals. Change `ref_500` to `in_sample` for in-sample LD. For population divergence, change the directory to `divergence/report` and use a panel such as `B_200` for 200 generations.

```r
d <- "rcc/v9-results/reference_size/report"
fits <- read.csv(file.path(d, "fit_metrics.csv"))
x <- subset(fits, panel == "ref_500" & method %in% c("RSS", "IW"))
totals <- aggregate(cbind(covered_cs, n_cs, covered_causal, L_true) ~ method, x, sum)
transform(totals, coverage = covered_cs / n_cs, power = covered_causal / L_true)
```

Coverage is the fraction of reported credible sets containing at least one causal SNP. Power is the fraction of true causal SNPs captured by any reported set, counting each causal SNP once per fit even if several sets contain it.

## Rerun the simulations

The [v9 simulation driver](rcc/rcc-finemapping-v9-susieRobust9015/README.md) uses susieRobust 0.0.0.9015 and susieR 0.16.6. The [SER add-on](rcc/rcc-v9-ser-addon) uses the same datasets. To check the simulation design, run the following from the repository root.

```sh
cd rcc/rcc-finemapping-v9-susieRobust9015
python3 verify_bundle.py
python3 tests/test_design.py
python3 tests/test_update.py
```

The full benchmark uses Python 3.11 or 3.12, R, and Slurm. In the same directory, run `bash setup.sh`, then `source setup.sh --activate`. Use `python submit_pipeline.py --dry-run --account YOUR_ACCOUNT --partition YOUR_PARTITION` to inspect the jobs. Remove `--dry-run` to submit. The original setup names UChicago cluster modules; adapt module names to your cluster.

## All of Us

Run the LDL-C analyses in an authorized Controlled Tier Researcher Workbench workspace with version 9 data. The final fitting scripts expect the frozen cohort, prepared locus inputs, and reference-panel checkpoints in that workspace. Set `WORKSPACE_BUCKET` to the authorized workspace bucket before running `python3 build_bundles.py` from directory 54. It produces code bundles with their own launch instructions. Exact replay of the frozen runs requires their private checkpoint specifications. The figure drivers also expect intermediate tables or fitted objects in the original directory layout. This repository collects analysis source code, with no All of Us participant data or saved study results.

The packaged R dependencies retain their analysis code. The public release normalizes archive ownership and removes personal contact information and stray session-history files. To choose a Slurm allocation across all drivers, set the standard Slurm environment variable `SBATCH_ACCOUNT`.


### In-sample tolerance analysis

Run the following from the repository root in an environment with the pinned R packages from directory 54 and RhpcBLASctl. The scripts read the prepared in-sample exports in `AoU-results/LDL/LDLR_SMARCA4_inputs_rep001/` and `AoU-results/LDL/LPA_in_sample_inputs/`. Each export contains a matrix index, a lossless binary LD matrix and aligned association rows. The LDLR export also includes the panel variant table. Exact replay requires access to these protected inputs.

```sh
Rscript output/pdf/ldl_tolerance_sensitivity_20261204/refit.R
Rscript output/pdf/ldl_tolerance_sensitivity_20261204/export_plot_data.R
python3 output/pdf/ldl_tolerance_sensitivity_20261204/render.py
```

The first command fits RSS and both IW tolerances to each locus. The second verifies the shared portions of the ELBO trajectories and recovery of the fifth RSS credible set.

## Supplementary simulation diagnostics

Run the signal-strength exporter where the completed v9 task archives are available. Supply the original run's bundle directory and its results directory, which contains the two experiment subdirectories named after the run ID. Place the output ZIP and its adjacent checksum in `rcc/v9_signal_strength_export/` in the plotting checkout. Extract the matching v9 report export under `rcc/v9-results/`, including its config.json and both experiment report directories. Use the config from the same run for both exports.

```sh
python3 rcc/v9_signal_strength_export/export_signal_strength.py --bundle /path/to/completed-v9-bundle --results-root /path/to/results --output rcc/v9_signal_strength_export/v9_signal_strength.zip
python3 output/pdf/v9_signal_strength/plot_signal_strength.py
python3 output/pdf/v9_iw100_runtime_without_spectrum/analyze_runtime.py
```

The runtime figure uses the recorded v9 timings. Spectral preparation includes the eigenvalue checks and projection of the association vector.
