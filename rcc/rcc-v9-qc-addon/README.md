# v9 QC add-on: DENTIST adapter + RSS and DENTIST-S + RSS

Fits only two additional methods on the completed v9 datasets, including in-sample LD. Existing RSS, regularized RSS, IW, IW100 and RSparsePro fits are imported for comparison and never rerun. Original v9 data, packages and results are read-only.

## Methods

* **DENTIST adapter + RSS** (`DENTIST + RSS` in machine-readable files): the same whole-locus matrix-input adapter described in Section S2.2, using the pinned DENTIST numerical kernel. Ten iterations, SVD proportion 0.5, diagnostic P < 5e-8, grouping P = 0.01, one thread. This is not a benchmark of the authors' complete genotype-file/windowing workflow. The adapter timeout is 3,600 seconds per attempt; timeout/errors are explicit terminal outcomes, not zero-power fits.
* **DENTIST-S + RSS**: compute single-effect ABF PIPs with standard errors 1/sqrt(N) and prior variance 0.04; use the largest-ABF-PIP SNP as the lead. Remove SNPs having lead r² > 0.6 and DENTIST-S P < 1e-4, then fit RSS. This filter is applied independently of locus eligibility. No iterative reselection of the lead.
* **Separate SLALOM locus flag**, recorded before filtering: eligible if maximum ABF PIP > 0.1; suspicious if eligible and at least one DENTIST-S outlier. Ineligible is null, not negative. This flag does not discard a whole locus. Undefined exact-LD tests are counted explicitly and follow the pinned diagnostic implementation.

Both pipelines use exactly the v9 baseline RSS implementation (bundled unchanged as `v9_fit.R`): susieR 0.16.6, raw supplied LD with **no ridge**, at most 10 effects (the original p-1 cap), max_iter = 100, absolute ELBO tol = 1e-4, estimate_prior_method = "optim", fixed residual variance 1, standardize = FALSE, scaled_prior_variance = 0.2, no refinement. Working sufficient statistics are XtX = N R, Xty = N v, yty = N. QC uses z = sqrt(N) v, not marginal Wald z. A singleton retained panel uses L = 1; an empty retained panel is a successful QC-empty outcome with no RSS fit.

95% CSs use minimum absolute pairwise correlation 0.5, evaluated on the supplied, unregularized LD among retained SNPs. PIPs and sets are mapped back to the original study SNP IDs. QC-removed SNPs have PIP zero. The full original causal set remains in the power denominator, including reference-unavailable and QC-removed causal SNPs. Valid nonconverged fits are scored. Errors and missing fits are not silently counted as zero power; primary comparisons use complete paired trajectories. No-retained-SNP outcomes contribute zero sets and zero power and are reported separately from RSS convergence.

## Dataset identity

The original v9 bundle and its full `results/` directory must remain on RCC. The downloaded report ZIP alone is insufficient. Default source: `../rcc-finemapping-v9-susieRobust9015`.

1. Verify the original configuration/code/environment against the specifications in the downloaded completed v9 reports.
2. Reuse the original Python environment and R library. No package upgrades or reinstallations.
3. Regenerate LD with identical demography, ancestry/mutation/split seeds, SNP filtering and ordering. Compare SHA256 fingerprints of every LD matrix, the study eigendecomposition, variant table and panel maps to the original v9 fingerprints. Stop before fitting if any differ.
4. Restore the original causal effects, noise and association vectors from each task's saved `truth` record. Do not resimulate associations.

Matching seeds alone is not treated as proof of exact reproduction: different numerical libraries/hardware can alter eigendecompositions. Fingerprint mismatch stops the locus rather than accepting an approximate match. Real RCC fingerprints are validated on RCC at setup/run time; local tests use isolated smaller fixtures.

Each experiment: 30 loci (10 each of 1, 1.5, 2 Mb), L_true = {1,2,3,5}, regional H = {0.001,0.005,0.01}, five independently sampled architectures/noise realizations per locus/L/H. N = 200,000. Reference sizes {5000,2500,1000,500,250}; divergence times {1,100,150,200,250}, N0 = 5000. Each dataset has five reference conditions plus in-sample LD. Total: **43,200 additional method attempts**, 21,600 per experiment.

The association model is unchanged: b = a sqrt[H / ((1-H) a' R a)], v = R b + e, e ~ N(0,R/N). Study MAF >= 0.01 and panel-specific removal of zero-variance genotypes are unchanged. QC is an additional method-specific filter, never a change to the simulated truth.

## Scheduling and storage

One 60-element array covers both experiments (1–30 reference-size; 31–60 divergence), with **32 concurrent locus jobs total**. Each locus gets one CPU, 48 GB and 24 hours by default. Each completed method is checkpointed immediately. `--missing-only` skips saved terminal outcomes; interrupted methods rerun. An active/pending previous add-on submission blocks overlapping submission. Two report jobs depend on array termination and can summarize partial results.

All genotypes, tree sequences, dense LD, eigendecompositions and per-fit files are created in node-local scratch and removed after the locus. Persistent output uses one `.pack/.json/.lock` triplet per association task: 1,200 task archives across both experiments. Approximately **4,800 new result files**, not hundreds of thousands; see `python file_budget.py`. This excludes bundled source and repeated submission logs. Reports read archived summaries without extracting all posteriors. Abrupt node failure can leave only node-local temporary files for scheduler/site cleanup.

## Setup and submission

From this bundle's RCC directory:

```bash
mkdir -p logs
bash -o pipefail -c 'bash setup.sh /path/to/project/rcc-finemapping-v9-susieRobust9015 2>&1 | tee logs/setup.log'
source setup.sh --activate
python verify_bundle.py
python file_budget.py
python submit_pipeline.py --dry-run --concurrency 32
python submit_pipeline.py --concurrency 32
```

Setup verifies both original experiments and compiles the adapter locally using the original R dependencies. It does not download/reinstall the Python/R environments. Requires the original archive packs/indexes, region fingerprints/maps and report tables. Keep the original source folder at its configured location throughout the run.

If an earlier upload stops with `No module named 'importlib.metadata'` before activation, run `module load python/3.11.9` and `module load R/4.3.1`, then rerun setup. That upload looked up the parent directory before loading Python. The corrected setup loads modules first; no package installation or data change is needed for this repair.

```bash
python check_progress.py
# After existing add-on jobs have ended, if interrupted work remains:
python submit_pipeline.py --missing-only --time 36:00:00 --concurrency 32
# To rebuild reports without fitting:
python submit_pipeline.py --report-only
# Once both report jobs finish:
python export_results.py
```

Default export refuses missing/error outcomes; use `--allow-provisional` to explicitly export an incomplete/error-containing snapshot. The exported `v9_qc_addon_results.zip` includes separate and combined baseline/add-on fit metrics, pooled performance by mismatch/H/L, CS records, QC removals, SLALOM flag frequencies, runtime/iterations/nonconvergence, plots, completion status and provenance. In-sample LD is included throughout. Export contains no LD or posterior packs; posterior/QC details remain in the compact RCC packs.

## Literature and interpretation

CARMA compared SuSiE after removing SLALOM-identified outlier SNPs in its inconsistent meta-analysis simulations (published Extended Data Fig. 5b). Its authors' manuscript reports little improvement from that filter and attributes this partly to missed inconsistencies associated with secondary signals. The RSparsePro simulation code likewise implements a DENTIST-S SNP filter before SuSiE, rather than rejecting whole loci. These comparisons motivate this add-on but do not predict performance under the v9 LD-matrix mismatch designs.

* CARMA: https://doi.org/10.1038/s41588-023-01392-0 ; authors' manuscript https://www.columbia.edu/~ii2135/ms_finemapping.pdf
* SLALOM: https://pmc.ncbi.nlm.nih.gov/articles/PMC9839193/
* DENTIST: https://doi.org/10.1038/s41467-021-27438-7
* RSparsePro comparison code: https://github.com/zhwm/RSparsePro_LD_analysis/blob/c0a054ca12f8f6ec863d0d81abff5bf8c2d4112a/sim/2_slalomsusie_ld.R

The previous S2.2 DENTIST adapter had poor in-sample performance; retain the adapter label and inspect causal-SNP removal diagnostics before interpreting new losses as a property of the published DENTIST method. Neither the manuscript nor its earlier figures are modified by this bundle.
