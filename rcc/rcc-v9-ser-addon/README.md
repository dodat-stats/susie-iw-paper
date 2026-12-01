# v9 SER add-on

Fit **SER (L=1)** with **susieR 0.16.6** on the completed v9 reference-size
and population-divergence datasets, including in-sample LD. No other methods
are refitted. The reports join SER to the six original v9 methods.

## Requirements

Keep the original bundle at
`/path/to/project/rcc-finemapping-v9-susieRobust9015`, including its
`results/` task packs, reports, `.venv`, `r-library`, and `.environment`.
Downloaded report-only exports do not contain the original association vectors.
The add-on reads this directory without modifying it and reuses its installed
environment. It does not compile or install packages.

## Dataset identity

Both experiments retain all 30 v9 loci: 10 each of 1, 1.5, and 2 Mb.
`L_true = {1,2,3,5}`, regional PVE `{0.001,0.005,0.01}`, and five association
replicates give 1,800 association datasets per experiment. Each is evaluated
with in-sample LD and five reference panels:

- Reference size: `N0 = {5000,2500,1000,500,250}`.
- Population divergence: `T = {1,100,150,200,250}`, with `N0=5000`.

There are **10,800 SER fits per experiment; 21,600 in total**.
The study size remains 200,000. Architecture, effect scaling, noise, SNP
ascertainment, and panel-specific SNP maps are unchanged. Associations are
restored from the original saved truth records, not newly simulated.
Missing reference-panel causal SNPs remain in the power denominator.

The original LD code, configurations, package environment, and seeds are
verified before submission. A locus job regenerates LD on node-local scratch
and checks the SHA256 hashes of every LD matrix, the eigendecomposition,
variant order, and panel maps against the original v9 fingerprints. It stops
on a mismatch before fitting. Only small LD summaries/fingerprints persist.

## Exact RSS settings

`fit.R` calls the frozen original `fit_model("RSS", ...)` in `v9_fit.R`, after
changing its component count from 10 to 1. It uses the public
`susieR::susie_ss` interface, as did v9, rather than passing score-scale z
statistics through the Wald-z adjustment in `susie_rss`.

| Setting | SER and original baseline RSS |
|---|---|
| Sufficient statistics | `XtX = N*R0`, `Xty = N*v`, `yty = N`, `n = N` |
| Supplied LD | Original panel LD, or study LD for in-sample; no ridge |
| Components | **SER: 1; original RSS: 10** |
| Maximum iterations | **100** |
| Tolerance | **1e-4**, absolute ELBO change |
| Residual variance | Fixed at 1 |
| Standardization | `FALSE` |
| Prior variance | Estimated; `estimate_prior_method="optim"` |
| Initial scaled prior variance | 0.2 |
| Other controls | `check_prior=FALSE`, `refine=FALSE` |
| Credible sets | 95%, exact all-pairs minimum absolute correlation >=0.5 |

The upstream convergence flag is recorded without overriding it. SER can
report zero CSs if its set fails purity or the fitted prior variance is zero.
Valid nonconverged fits are scored, as in v9. `fitting.L_max=10` in the config
is retained as part of the immutable source contract; the SER override is
`ser.L=1`. The unused IW settings are also retained for source verification.

A small predetermined audit (region 1, draw 1, `L_true` 1 and 3, both
experiments) compares SER with saved converged v9 IW/IW100 SER fallbacks when
available. It records PIP differences and study-index CS agreement separately.
These audit results never select or change the new fits. The old fallbacks
used a 200-iteration cap, whereas this comparator matches baseline RSS's cap
of 100. The report identifies any audit discrepancy.

## Execution and storage

- One 60-locus Slurm array, **at most 32 concurrent locus jobs total**.
- Per locus: 1 CPU, 48 GB, 24 hours. Two dependent report jobs: 12 GB, 4 hours.
- 1,200 task packs, each with one index and lock: 3,600 files.
- Including locus summaries, logs and reports: **about 4,900 new files**,
  excluding this source bundle and extra logs from repeated submissions.
- No persistent LD matrices, eigenvectors, genotypes, or tree sequences.
- Every completed fit is checkpointed inside its task pack. Resume skips it.
- Reports read small JSON entries directly, without extracting task archives
  or scanning all saved posterior arrays.

Finished per-fit posterior summaries, PIPs, CSs, iterations, runtime and
convergence remain inspectable inside packs. The downloadable report export
contains tables and figures, not posterior packs or LD matrices.

## Reports and recovery

See `RUN_COMMANDS.md` for upload and submission commands. Inspect progress:

```bash
python check_progress.py
```

After all jobs, including reports, finish:

```bash
python export_results.py
```

This writes `v9_ser_addon_results.zip` and its SHA256 file. Each experiment
includes SER and combined performance tables/plots, runtime and iteration
summaries, nonconvergence counts, CS tables, SNP availability, and identity
audits. Coverage is pooled covered sets / reported sets. Power is pooled
distinct causal SNPs captured / all causal SNPs. Intervals use 5,000
length-stratified paired locus bootstrap replicates. Primary comparisons
require complete paired method/panel trajectories. Missing/errors are
explicitly recorded; zero-set fits contribute zero power and no coverage
denominator.

If a locus times out, wait until the previous add-on jobs finish, then resume:

```bash
python submit_pipeline.py --missing-only --concurrency 32 --time 36:00:00
```

An active prior submission is rejected to prevent overlapping work. Completed
terminal error records are preserved for diagnosis rather than silently
overwritten. If reports alone need refreshing, use
`python submit_pipeline.py --report-only`. Generated plotting caches are
excluded from scientific provenance and cannot invalidate a completed run.

For an intentional incomplete snapshot, rebuild reports and use
`python export_results.py --allow-provisional`; the export records its status.
