# V9 study-size experiment: N = 20,000, RSS and IW

Reference-size experiment only, at regional PVE 1%. This is a new simulation of a 20,000-person study cohort and a disjoint 5,000-person reference pool. It is not a downsample of the old 200,000-person simulation. The v9 scientific kernels, package archives, and seed namespaces are unchanged; changing the ancestry sample size changes the realized LD, SNPs, and associations.

## Design

| Setting | Value |
|---|---|
| Study sample | 20,000 diploid individuals |
| Reference panels | Nested 5,000, 2,500, 1,000, 500, 250 diploid individuals |
| Sanity benchmark | In-sample LD, once per association dataset and method |
| Locus lengths | 1, 1.5, 2 Mb; 10 independent loci per length (30 total) |
| True causal SNP count | 1, 2, 3, 5 |
| Regional PVE | 1% |
| Association draws | 5 independent causal configurations/effect/noise draws per locus and true causal count |
| Total | 600 association datasets; 6 LD conditions; 2 methods; 7,200 reported fits |
| Genealogy | EUR OutOfAfrica_2T12, including catalog migration; recent 100 generations DTWF, then Hudson |
| Rates | Recombination 1e-8 and mutation 2.36e-8 per bp per generation |
| Variant selection | Biallelic study SNPs with study MAF >= 0.01; no SNP-count pruning |
| Reference filtering | Remove zero-variance dosage SNPs separately in each reference panel; no reference MAF threshold |
| Causal selection | Uniform without replacement from all study-eligible SNPs; no causal-correlation restriction |
| Master seed | 20261103, deterministic value-based v9 seed namespaces |

For each association draw, sample independent standard-normal causal effects `a`, set `b = a * sqrt(H / ((1-H) * a' R a))`, and simulate `v = R b + e`, with `e ~ N(0, R/N)`, `H=0.01`, and `N=20000`. Thus residual variance is one and regional genetic variance is `H/(1-H)`. The same full-study causal truth, effects, and association vector are shared across all six LD conditions and both methods. Removing reference-monomorphic SNPs does not redraw causal SNPs, rescale effects, or remove causal SNPs from the primary power denominator.

## Fitting

Both methods use at most 10 fitted components, 95% credible sets, and minimum absolute within-set correlation 0.5, assessed using the supplied LD.

- **RSS:** v9's ordinary, unregularized SuSiE-RSS sufficient-statistics wrapper, `susieR::susie_ss(XtX=N*R0, Xty=N*v, yty=N, n=N)`. No added ridge. Residual variance fixed to one, `standardize=FALSE`, estimated prior variance with `estimate_prior_method="optim"`, `scaled_prior_variance=0.2`, `max_iter=100`, `tol=1e-4`, and absolute ELBO convergence. The Gaussian score is `sqrt(N)*v`; no Wald-score/PVE conversion is applied. This preserves v9's fitted likelihood.
- **IW:** `susieRobust::susie_iw(v, R0, N)` with initial eta0 values `{100,1000,5000,10000}`, `max_iter=200` **per start**, `tol=1e-4`, and the same v9 optimization, shrinkage bounds, and SER fallback. Select the highest-ELBO converged start; if none converges, retain the highest-ELBO finite fit and flag nonconvergence. Record all initialization histories and ELBO trajectories. The 7,200 fit count treats a four-start IW fit as one method result.

Pinned sources: **susieR 0.16.6** (`97feba561dda5402fb9d70fabc715cb49030101f`) and **susieRobust 0.0.0.9015** (`70136c0c21485c105a350f27711be67df6d075d6`). Exact source archives and checksums are included. Generic v9 adapters retain unused method branches for reproducibility, but the frozen configuration permits only RSS and IW. The GCC/R include-order fix from the working v9 installer is retained (`-include math.h`, not `cmath`). R and Python dependencies are installed into this bundle's local libraries.

## RCC execution and storage

Use the copy-and-paste commands in `RUN_COMMANDS.txt`. Default resources are one CPU, 48 GB, and 24 hours per locus. The requested concurrency cap is 32; only 30 independent locus jobs exist, so the array displays `%30`. A dependent report job requests one CPU, 12 GB, and four hours. There is no divergence array and no additional main-v9 methods.

LD matrices, eigendecompositions, tree sequences, genotypes, and loose per-fit files live only in node-local scratch. No LD audit subset is retained. A direct call to `generate.py` without the locus-managed scratch context is rejected. Completed fits are checkpointed immediately into append-only task archives. Each of the 600 tasks has a pack, index, and lock file. Estimated persistent experiment file count is **2,501**, including small locus summaries, logs, and report allowances. This excludes installed software, bundle source files, and extra logs from repeated submissions. Compact archives still use disk space; this is a file-count reduction, not a promise of tiny total storage.

The report reads compact archives without extraction. Do not unpack all fit records into the project directory. Saved summaries include SNP counts, panel-to-study maps, LD checksums, and relative Frobenius distance, sufficient to verify reconstruction without storing LD.

## Progress, recovery, and export

After activation:

```bash
python check_progress.py
python runtime_summary.py
squeue -u "$USER"
```

After all existing jobs have stopped, resume only unfinished loci with:

```bash
python submit_pipeline.py --missing-only --concurrency 32 --time 36:00:00
```

Previously checkpointed fits are not repeated; LD is regenerated only for unfinished loci and verified against saved fingerprints. An existing nonconverged result is a saved outcome, not a missing fit. Overlapping submissions are rejected. If a locus fails abruptly, its node-local scratch is left to scheduler/site cleanup; no dense matrices are moved to project storage.

A report job is submitted automatically. If it fails after all loci finish, use `python submit_pipeline.py --report-only`. Once the report is complete:

```bash
python export_results.py
sha256sum -c v9_n20000_results.zip.sha256
```

The export contains report tables, figures, configuration, and provenance, not the posterior packs or LD. Errors/incomplete results block a final export; `--allow-provisional` explicitly permits an inspection snapshot. See `ANALYSIS_PLAN.md` for estimands and `VALIDATION.md` for the tests actually run locally. The full 30-locus experiment has not been run locally.
