# FiniMOM add-on to the completed CARMA S21/v9 experiment

This is a paired extension, not a new simulation experiment. It fits only FiniMOM;
RSS, IW, CARMA and CARMA → SuSiE are read from the completed original archives.
The original bundle, its frozen configuration, and saved fits are not changed.

## Design

- 20 independent EUR loci, each 1 Mb; five association draws per locus.
- N = 200,000; three normally distributed causal effects; h² = 0.005.
- In-sample LD and nested reference panels N₀ = 5,000, 2,500, 1,000, 500, 250.
- All original eligible variants; study MAF ≥ 1%; panel-specific invariant-SNP removal.
- 100 identical original association datasets × six panels = 600 new FiniMOM fits.
- This experiment varies reference size, not population divergence time.

The original `.pack` archives on RCC are required. Downloaded summary CSV files
alone do not contain the association inputs. The worker reads archived truth/v,
regenerates each locus using the original Python environment and unchanged source,
and requires exact matches to all saved LD, spectrum, variant-table and panel-map
SHA-256 fingerprints. It stops if they differ. LD remains temporary node-local data.

## FiniMOM configuration

Author source: <https://github.com/vkarhune/finimom>, version 0.3.1,
commit `55e31b05fde29e43dcb930de4d4217698d2949dc` (bundled unchanged).
The local source was clean when archived; this is a fixed reproducible version,
not a claim about the current upstream HEAD.

- Native Laplace route (`ala=FALSE`), maximum model size 10.
- Default 12,500 iterations; default 2,500 burn-in; one predetermined seed per input.
- `beta=v`, `se=1/sqrt(N)`, `n=N`, `standardize=FALSE`, `eaf=NULL`:
  the existing Gaussian summary-statistic simulation uses standardized-genotype
  and residual-variance-one units. No marginal-Wald transformation is applied.
- Native tau calibration from N, with its default detectable-effect threshold;
  tau is not CARMA's tau and is not tuned using simulated h² or causal truth.
- `insampleLD=TRUE`, native u=2 for the study LD; FALSE, native u=2.25 otherwise.
- Default high-LD clumping at r² = 0.99².
- `check_ld=TRUE` for reference LD, FALSE for study LD. This follows the
  [author's reference-LD recommendation](https://vkarhune.github.io/finimom/articles/tutorial.html#using-out-of-sample-ld-matrix),
  and is an explicit departure from the function's literal `check_ld=FALSE` default.
- Native 95% credible sets, `purity=NULL`, are the primary comparison. A separate
  sensitivity analysis discards whole sets with minimum absolute correlation < 0.5,
  matching the SuSiE purity criterion. It does not use FiniMOM's optional
  member-pruning purity argument. Both native and filtered counts are retained.

No outcome-based seed selection, longer-chain retry, prior tuning, or successful-fit
subset selection is applied. Full native results, PIPs, CS membership, warnings and
within-chain diagnostics are saved. `completed_unassessed` means only that the fixed
MCMC call returned valid output. Differences between the first and second halves of
the retained chain are descriptive diagnostics, not a convergence certificate.
If mixing looks poor, longer/multiple chains should be a separately specified
sensitivity experiment, not selectively substituted primary results.

## Submission and storage

See `RUN_COMMANDS.txt` for copy-and-paste commands. First activate the original
experiment's environment with `source ./activate.sh ../rcc-carma-s21-v9`;
the login node's default Python may be too old. Then `python3 submit.py` submits:

1. Setup job: isolated FiniMOM installation; exact wrapper-equivalence and scoring tests.
2. A 20-locus array after successful setup, up to 20 concurrent jobs, one CPU and
   48 GB per job, 24-hour limit. Each job regenerates one locus and performs 30 fits.
3. A report job after the array ends, even if some tasks failed.

The time limit is a resource ceiling, not an estimated completion time. Runtime
depends on native CS construction and MCMC as well as LD generation. Setup and
queue delays are separate. All numerical libraries are restricted to one thread.

Each completed fit has its own ZIP checkpoint and SHA-256 file. A restarted locus
skips every verified checkpoint. Process crashes/timeouts are retried on resume;
recorded method errors remain explicit terminal outcomes. Do not edit a running
or partially completed add-on's scientific files. Its manifest binds the original
experiment, add-on source/configuration, source packages and installed R environment.

The original base is expected at `/path/to/project/rcc-carma-s21-v9`.
Setup reuses its Python environment and R dependencies without reinstalling them;
FiniMOM and roptim are installed in this add-on's own `r-library`.

## Results

`results/finimom_addon_results.zip` contains compact comparison outputs:

- all 3,000 fit-level rows, explicit completion/error counts;
- FiniMOM native CS details and within-chain diagnostics;
- five-method performance and runtime summaries and a four-panel PDF/PNG;
- a separately labelled purity-filtered sensitivity PDF/PNG and summary;
- provenance and analysis definitions.

Figures require all 3,000 fits to have valid output. Missing/error inputs remain
visible in completion tables; the primary cohort is never silently reduced.
Confidence intervals use the original 5,000 paired locus-bootstrap resamples,
retaining all five draws and all panels at each sampled locus. Coverage pools
covered/reported CS; power pools distinct captured/original causal variants,
including any causal variants unavailable in a panel.

Runtime measures the full native FiniMOM call (tau, clumping, discrepancy checking,
MCMC, PIPs and CS), excluding loading, LD generation, diagnostics and storage.
Original IW time includes its eigendecomposition and all four starts; the original
CARMA → SuSiE time includes shared CARMA time. MCMC and IBSS iteration counts are
not comparable. Completed-attempt times omit work lost to interrupted jobs.

The archive keeps the full native R objects on RCC; the compact export is sufficient
for comparison figures. Existing manuscript figures are not replaced before the
FiniMOM experiment finishes and is reviewed.
