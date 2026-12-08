# LDLR–SMARCA4 case study

From this directory, set `WORKSPACE_BUCKET` to the authorized workspace bucket and run `python3 build_bundle.py` once. The builder records the target bucket in the generated settings. It uses the shared fitting template in directory 54.

Inside the Workbench workspace containing the original frozen case-study specification, cohort, locus inputs and reference draws, extract the generated ZIP, enter `ldl_ldlr30_sim_matched`, and run `bash start.sh`. Use `bash status.sh` to check progress. The original run used a 16 GB notebook VM. The three in-sample fits plus three methods at three reference sizes across 30 draws give 273 fits.

For the supplementary figures, extract the summary and plot-data ZIPs into their respective `AoU-results/LDL/simulation-matched/ldl_ldlr30_sim_matched_summary/` and `ldl_ldlr30_sim_matched_plot_data/` directories in the analysis checkout. Run these commands from the repository root.

```sh
Rscript output/pdf/ldlr30_update_20261202/build_view.R
Rscript output/pdf/ldlr30_update_20261202/render.R
```
