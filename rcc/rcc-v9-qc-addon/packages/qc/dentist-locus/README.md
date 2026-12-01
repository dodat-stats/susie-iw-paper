# DENTIST on a pre-specified locus

This is the whole-locus adapter used by both six-method pilots. It calls the
pinned upstream numerical kernel on every supplied variant, bypassing genomic
window construction. Upstream source and license are in `../vendor/DENTIST`;
revision `2fefddb1bbee19896a30bf56229603561ea1dba8`.

Build from the bundle root with `python reproduce.py build-dentist` after R setup.
Run `python reproduce.py check --mode pilot` for small synthetic method checks.
`build.py` resolves BH/RcppEigen headers through R and OpenMP through the active
conda environment (`DENTIST_OPENMP_PREFIX` can override it). It writes a new
`build-manifest.json` and local executable; neither is included in the transfer.
The same compile-only changes remove an unused MKL header and use an integer
constant for a genotype lookup table. The numerical kernel is unchanged.

## Inputs and usage

```r
source("dentist-locus/dentist-locus.R")

# Our Section 5.1 model uses z = sqrt(N) * v.
# For ordinary GWAS inputs, supply the signed z-scores directly.
qc <- dentist_locus(
  z = sqrt(N) * v,
  R0 = R0,
  N_ref = 5000L,
  ids = variant_ids,
  output_prefix = "dentist-locus/my-locus"
)

qc$removed                         # Original 1-based variant indices
qc$statistics[qc$removed, ]         # Statistics and p-values for flagged variants
keep <- qc$keep
```

- `R0` must be a correlation matrix, with a unit diagonal, in exactly the same
  variant order and effect-allele orientation as `z`. Use the supplied reference
  LD, before applying the separate RSS ridge.
- `N_ref` is the sample size used to estimate reference LD. It is **not** the GWAS
  sample size. DENTIST uses it in the eigencomponent count.
- `ids` is optional. Matching names are checked when present; unnamed matrices
  require the caller to ensure ordering. Allele harmonization, MAF and imputation
  quality QC must be performed before calling this matrix interface.
- No chromosome, position, genetic distance, genotype file or artificial
  extension of the locus is required.
- This adapter requires at least 20 variants and 20 representatives after
  duplicate compression. That is an interface guard, not a published minimum
  sample size recommendation or a guarantee of sufficient numerical rank.

The wrapper checks finite values, dimensions, symmetry, unit diagonal and names.
It expects valid positive semidefinite LD; it does not repair LD or add a ridge.
Upstream numerical failures, including insufficient rank, are reported as failed
subprocesses with a log. They are not converted into successful QC runs.

## Passing retained variants to SuSiE-RSS

For the existing Section 5.1 sufficient-statistic model:

```r
if (length(keep)) {
  retained_R0 <- R0[keep, keep, drop = FALSE]
  rss_R <- (1 - 1e-6) * retained_R0 + 1e-6 * diag(length(keep))
  rss <- susieR::susie_suff_stat(
    XtX = N * rss_R, Xty = N * v[keep], yty = N, n = N,
    L = min(5L, length(keep)), residual_variance = 1,
    estimate_residual_variance = FALSE,
    scaled_prior_variance = .2, estimate_prior_variance = TRUE,
    standardize = FALSE, check_prior = FALSE,
    coverage = NULL, max_iter = 500L, tol = 1e-3
  )
  stopifnot(isTRUE(rss$converged))  # In a benchmark, record a failure if false.
  cs <- susieR::susie_get_cs(rss, coverage = .95, Xcorr = NULL)$cs
  purity <- vapply(cs, function(s) {
    if (length(s) < 2L) 1 else min(abs(retained_R0[s, s, drop = FALSE]))
  }, numeric(1))
  final_sets <- lapply(cs[purity >= .5], function(s) keep[s])
} else {
  final_sets <- list()
}
reported_L <- length(final_sets)
```

Set membership is mapped back to original variant indices. All original causal
variants remain in the power denominator, including variants removed by QC.
For real-data z-scores, use the appropriate `susie_rss` interface rather than
assuming the simulation's exact `z = sqrt(N) * v` identity.

## Core implementation

The essential call is:

```cpp
runDENTIST<double>(N_ref, z.data(), J + 1, threads,
    predicted.data(), prediction_r2.data(), residual.data(),
    duplicate.get(), iterations_retained.data(),
    0, 0, J, R.data(), opt);
```

Upstream uses `cutoff - 1` as the matrix dimension, hence `J + 1`. The last three
index arguments specify a window beginning at zero and output indices `[0,J)`.
Every variant is included. `runDENTIST` performs near-duplicate compression,
calls `DENTIST` in `main/inversion.cpp`, and expands predictions to the original
variant order, accounting for the sign of LD.

Inside `DENTIST`, upstream fixed random seeds create prediction/testing subsets.
`oneIteration` constructs the LD matrices for those subsets, eigendecomposes the
predictor matrix, and uses its retained eigencomponents to calculate predictions
and prediction variances. The two subsets exchange roles; filtering and
repartitioning follow the upstream iteration code.

For a target variant j and prediction set A, the conceptual calculation is

\[
\widehat z_j=(R_0)_{jA}(R_0)_{AA}^{+}z_A,\qquad
T_j=\frac{(z_j-\widehat z_j)^2}
{1-(R_0)_{jA}(R_0)_{AA}^{+}(R_0)_{Aj}},
\]

where the superscript `+` denotes DENTIST's truncated eigen inverse. The code
retains at most `floor(svd_prop * min(length(A), N_ref))` components, additionally
limited by eigenvalues at least `1e-4`. It requires more than one retained
component. This is a component-count rule, not a proportion of explained LD
variance. The implementation performs eigen decompositions of predictor subsets;
this adapter does not introduce a new inverse-update trick.

## Explicit settings and reproducibility

The adapter explicitly defaults to 10 iterations and an eigencomponent proportion
of 0.5, matching the paper and public README. The pinned source constructor uses
8 and 0.4; we override these two values and the GWAS grouping threshold. The GWAS grouping threshold is also explicitly overridden to 0.01. Other settings retain the pinned source
defaults. Thus this is not a claim that every setting exactly matches the paper.

| Setting | Value |
| --- | --- |
| Iterations | 10 (paper/public README) |
| Eigencomponent proportion | 0.5 (paper/public README) |
| GWAS p-value grouping threshold | 0.01 (explicit paper override) |
| Internal filtering p-value threshold | 5.0369e-8 |
| Final outlier p-value threshold | 5e-8 |
| Near-duplicate threshold parameter | r-squared = 0.99 |
| Genomic-control rescaling | Off |
| Threads | 1 |

The duplicate comparison uses the upstream rounded absolute-correlation threshold
`round(sqrt(.99) * 1000) / 1000`, i.e. 0.995. A duplicate flag means that a variant
was represented by another variant during the matrix calculation; it does not
automatically mean removal. Its final statistic uses its own observed z-score.

`n_iter`, `svd_prop` and `threads` can be changed through the R interface.
For equivalent comparison with the original command-line executable, pass
`--iteration-num 10 --SVD-trunc-prop 0.5` explicitly. Validation uses these flags.
`p_threshold` changes the final reporting/removal threshold only, not upstream
iteration settings. Default values are recorded in every result. The upstream
partition seeds are fixed internally; R's `set.seed()` does not change them.

## Outputs and interpretation

`qc$statistics` has one row per input variant:

- `predicted_z`: the prediction from other variants.
- `prediction_r2`: the variance term subtracted from one in the denominator.
- `statistic`, `p_value`, `minus_log10_p`: the DENTIST discrepancy test.
- `duplicate`: whether upstream near-duplicate compression used a representative.
- `iterations_retained`: upstream internal retention counter, not convergence.
- `removed`: whether the final p-value is below `p_threshold`.

Large statistics indicate disagreement between the association and what reference
LD predicts. They do not establish that the variant is noncausal, identify the
source of disagreement, or estimate a locus-wide mismatch parameter.

Predictions for variants excluded from later predictor pools are their last
available upstream predictions; the adapter does not refit them separately.
The original genomic writer omits rows with both prediction and prediction R2
equal to zero. This adapter retains such rows because it has explicitly supplied
every variant to the kernel; zero prediction can be legitimate, as the zero-score
validation demonstrates.

The `.tsv` stores raw numeric outputs; the `.rds` also stores IDs, p-values,
decisions, settings, runtime and binary hash. The `.log` records native messages.
Temporary full-precision binary inputs are removed after execution. Existing
output prefixes are protected against overwrite. The subprocess boundary also
prevents an upstream `exit()` on numerical failure from terminating R.
