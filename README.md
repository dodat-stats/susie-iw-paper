# SuSiE-IW manuscript analysis code

Analysis scripts for *Powerful and calibrated fine-mapping from summary data by modeling linkage disequilibrium mismatch* (Dat Do, Peter Carbonetto and Matthew Stephens). The R package implementing SuSiE-IW is [susieRobust](https://github.com/stephenslab/susieRobust).

| Analysis | Start here |
| --- | --- |
| Reference-size and population-divergence simulations (Figures 2–3) | [Simulation driver and design](rcc/rcc-finemapping-v9-susieRobust9015/README.md). This is the v9 run with susieRobust 0.0.0.9015 and susieR 0.16.6. The SER comparison uses the sibling `rcc-v9-ser-addon` directory. |
| Figure 1 simulated example | [Fitting](tex/figure1/prepare_three_panel_draft.R) and [drawing](tex/figure1/draw_three_panel_v6.py). The small CSVs are simulation-derived plotting inputs. From the repository root, run `python3 tex/figure1/draw_three_panel_v6.py` to redraw the figure. |
| Supplementary simulation comparisons | The sibling directories under [rcc](rcc) contain the smaller study sample, RSparsePro sensitivity, CARMA, FiniMOM, and LD-consistency analyses. |
| All of Us LDL-C fits | [Final LDL-C workflow](susieRobust-main/AoU-30-loci/54_ldl_simulation_matched). The template includes phenotype and genotype preparation routines, reference-panel construction, RSS/IW/RSparsePro workers, and reporting. |
| LDLR–SMARCA4 case study | [Thirty-draw Workbench bundle and figure commands](susieRobust-main/AoU-30-loci/55_ldlr30_sim_matched/README.md). Directory 54 includes both LDLR–SMARCA4 and APOB in the multi-locus analysis. Its separate 30-draw APOB bundle is an earlier analysis. |
| HLA | [HLA analysis](susieRobust-main/AoU-30-loci/50_ldl_hla/README.md), with the R setup, RSparsePro recovery, and purity diagnostics in adjacent directories 51–53. |
| Manuscript figures and summaries | [Simulation figures](output/pdf/v9_manuscript_figures) and [LDL-C summaries and plots](output/pdf/ldl_simulation_matched_update), including the main APOE figure. Run figure scripts from the repository root unless their instructions specify otherwise. |

**Simulation quick check.** From the repository root, run:

```sh
cd rcc/rcc-finemapping-v9-susieRobust9015
python3 verify_bundle.py
python3 tests/test_design.py
python3 tests/test_update.py
```

The full benchmark uses Python 3.11 or 3.12, R, and Slurm. In the same directory, run `bash setup.sh`, then `source setup.sh --activate`. Use `python submit_pipeline.py --dry-run --account YOUR_ACCOUNT --partition YOUR_PARTITION` to inspect the jobs. Remove `--dry-run` to submit. The original setup names UChicago cluster modules; adapt module names to your cluster.

**All of Us.** Run the LDL-C analyses in an authorized Controlled Tier Researcher Workbench workspace with version 9 data. The final fitting scripts expect the frozen cohort, prepared locus inputs, and reference-panel checkpoints in that workspace. Set `WORKSPACE_BUCKET` to the authorized workspace bucket before running `python3 build_bundles.py` from directory 54. It produces code bundles with their own launch instructions. Exact replay of the frozen runs requires their private checkpoint specifications. The figure drivers also expect intermediate tables or fitted objects in the original directory layout. This repository collects analysis source code, with no All of Us participant data or saved study results.

The packaged R dependencies retain their analysis code. The public release normalizes archive ownership and removes personal contact information and stray session-history files. To choose a Slurm allocation across all drivers, set the standard Slurm environment variable `SBATCH_ACCOUNT`.


### In-sample tolerance analysis

Run the following from the repository root in an environment with the pinned R packages from directory 54 and RhpcBLASctl. The scripts read the prepared in-sample exports in `AoU-results/LDL/LDLR_SMARCA4_inputs_rep001/` and `AoU-results/LDL/LPA_in_sample_inputs/`. Each export contains a matrix index, a lossless binary LD matrix and aligned association rows. The LDLR export also includes the panel variant table. Exact replay requires access to these protected inputs.

```sh
Rscript output/pdf/ldl_tolerance_sensitivity_20261204/refit.R
Rscript output/pdf/ldl_tolerance_sensitivity_20261204/export_plot_data.R
python3 output/pdf/ldl_tolerance_sensitivity_20261204/render.py
```

The first command fits RSS and both IW tolerances to each locus. The second verifies the shared portions of the ELBO trajectories and recovery of the fifth RSS credible set.

### Supplementary simulation diagnostics

Run the signal-strength exporter where the completed v9 task archives are available. Supply the original run's bundle directory and its results directory, which contains the two experiment subdirectories named after the run ID. Place the output ZIP and its adjacent checksum in `rcc/v9_signal_strength_export/` in the plotting checkout. Extract the matching v9 report export under `rcc/v9-results/`, including its config.json and both experiment report directories. Use the config from the same run for both exports.

```sh
python3 rcc/v9_signal_strength_export/export_signal_strength.py --bundle /path/to/completed-v9-bundle --results-root /path/to/results --output rcc/v9_signal_strength_export/v9_signal_strength.zip
python3 output/pdf/v9_signal_strength/plot_signal_strength.py
python3 output/pdf/v9_iw100_runtime_without_spectrum/analyze_runtime.py
```

The runtime figure uses the recorded v9 timings. Spectral preparation includes the eigenvalue checks and projection of the association vector.
