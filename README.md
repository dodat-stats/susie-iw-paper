# SuSiE-IW manuscript analysis code

Analysis scripts for *Powerful and calibrated fine-mapping from summary data by modeling linkage disequilibrium mismatch* (Dat Do, Peter Carbonetto and Matthew Stephens). The R package implementing SuSiE-IW is [susieRobust](https://github.com/stephenslab/susieRobust).

| Analysis | Start here |
| --- | --- |
| Reference-size and population-divergence simulations (Figures 2–3) | [Simulation driver and design](rcc/rcc-finemapping-v9-susieRobust9015/README.md). This is the v9 run with susieRobust 0.0.0.9015 and susieR 0.16.6. The SER comparison uses the sibling `rcc-v9-ser-addon` directory. |
| Figure 1 simulated example | [Fitting](tex/figure1/prepare_three_panel_draft.R) and [drawing](tex/figure1/draw_three_panel_v6.py). The small CSVs are simulation-derived plotting inputs. From the repository root, run `python3 tex/figure1/draw_three_panel_v6.py` to redraw the figure. |
| Supplementary simulation comparisons | The sibling directories under [rcc](rcc) contain the smaller study sample, RSparsePro sensitivity, CARMA, FiniMOM, and LD-consistency analyses. |
| All of Us LDL-C fits | [Final LDL-C workflow](susieRobust-main/AoU-30-loci/54_ldl_simulation_matched). The template includes phenotype and genotype preparation routines, reference-panel construction, RSS/IW/RSparsePro workers, and reporting. |
| HLA | [HLA analysis](susieRobust-main/AoU-30-loci/50_ldl_hla/README.md), with the R setup, RSparsePro recovery, and purity diagnostics in adjacent directories 51–53. |
| Manuscript figures and summaries | [Simulation figures](output/pdf/v9_manuscript_figures) and [LDL-C summaries and plots](output/pdf/ldl_simulation_matched_update), including the APOE and APOB plots. Run figure scripts from the repository root unless their instructions specify otherwise. |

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
