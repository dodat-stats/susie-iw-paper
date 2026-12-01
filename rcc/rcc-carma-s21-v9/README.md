# CARMA comparison using the v9 experiment-2 design

This separate RCC bundle compares SuSiE-RSS, SuSiE-IW, CARMA, and CARMA followed
by SuSiE. Existing bundles/results are untouched. RUN_COMMANDS.txt contains
copy-and-paste setup, submission, monitoring, recovery, export, and download.

## Simulation and prior

- 20 independent 1-Mb EUR loci, using the v9 OutOfAfrica_2T12 simulation code.
- N=200,000 study individuals; independent 5,000-person reference pool.
- Five independent causal-architecture/noise draws per locus: 100 datasets.
- Three unrestricted uniformly sampled causal SNPs; independent normal relative
  effects jointly scaled to exact regional h2=0.005.
- In-sample LD plus nested reference sizes 5000, 2500, 1000, 500, 250.
- Four method results per dataset/panel: 2,400 results, including 600 CARMA searches.
- Spike-and-slab CARMA: tau=3.84146/(N*0.01)=0.00192073. The 1% value is a prior
  upper bound on per-variant PVE; simulated h2 does not tune this prior.

The master seed and region/design/L/h2/draw seed scheme match the v9 S2.1 bundle.
Simulation, SNP filtering, and demographic modules are copied unchanged; hashes
are in DESIGN_CHANGES.json. This run regenerates all data and fits, without
importing previously selected results. Bitwise identity across different
numerical/software environments is not promised.

Study SNPs have MAF >=0.01, without SNP caps or LD pruning. Causals are sampled
from the study universe BEFORE reference filtering. Each panel drops only its
own zero-variance SNPs, with no reference MAF cutoff or cross-panel intersection.
Missing causals are not redrawn; effects/statistics are not rescaled. Primary
power includes all original causal SNPs. Panel-to-study maps are saved.

Effects use residual variance one: beta = a sqrt[h2 / ((1-h2) a'R a)],
v = R beta + epsilon, epsilon ~ N(0,R/N), and z=sqrt(N)*v.

## Methods

SuSiE-RSS: pinned susieR 0.16.6, supplied LD without ridge, susie_ss with
XtX=N*R and Xty=N*v, residual variance fixed at 1, max_iter=100, tol=1e-4,
estimated prior variance, L_max=10. Native sets use exact purity >=0.5.

SuSiE-IW: pinned susieRobust 0.0.0.9015 (70136c0), matching v9 S2.1.
Four eta0 initializations 100,1000,5000,10000; max_iter=200 PER start, tol=1e-4,
native multistart selection and v9 fallback settings. Time includes the shared
eigendecomposition, all starts, and postprocessing. See config.json for bounds.

CARMA: pinned upstream 856f0fb; unchanged R/statistical C++ code. Source archive
only adapts build paths to gsl-config. all.iter=3, all.inner.iter=10,
Max.Model.Dim=200000, num.causal=10, lambda.list=list(1), rho.index=0.95,
outlier.switch=TRUE (including in-sample), outlier.BF.index=1/3.2,
epsilon.threshold=1e-5, BF.index=10, y.var=1. Native credible sets are retained
without an additional SuSiE purity filter. Outlier indices and stopping
metrics are retained. Native errors remain visible, without algorithm patches.

CARMA -> SuSiE: remove CARMA-flagged variants, run the same unregularized RSS
configuration on retained LD/statistics, then map PIPs/sets back to original
panel and study indices. Removed variants get PIP zero. One CARMA run serves
both methods; its checkpoint is restored if only downstream RSS is missing.
Pipeline time includes CARMA plus downstream RSS; additional_seconds records
only downstream fitting. Do not sum CARMA and pipeline times as actual compute,
because the CARMA stage is shared.

## Execution and recovery

Setup: 1 CPU, 16 GB, 2-hour Slurm job. A dependent launcher submits production
only after setup AND tests succeed. Disconnect after both job IDs print.
Dependencies install from CRAN/PyPI; pinned method sources are bundled. Compiler
compatibility flags are installer-local; no changes to user ~/.R/Makevars.

Production: one array of 20 locus jobs, up to 20 concurrent, each requesting
1 CPU, 48 GB, 24 hours. Each locus runs five draws and 120 method results.
The wall limit is not a completion guarantee, particularly for small reference
panels. A dependent report runs after all array tasks end.

Each completed method is saved immediately in an indexed task archive. Dense
LD/eigenvectors live only in node-local scratch. On resume, locus LD is
regenerated with original seeds and checked against saved fingerprints;
completed fits are skipped. Complete loci need no regeneration. Checkpoints
have checksums and crash-safe commits. Results are isolated under
results/carma_s21_v9_r20_1Mb_d5_L3_h005_pve01_reference_size/.

Use --missing-only after this bundle's previous jobs have ended. Terminal method
errors are saved outcomes, not automatically retried. Scientific code/settings
changes require a new run_id. Do not delete active locks or modify config.json
while running. Exports are compact; full posterior/truth archives stay on RCC.
file_budget.py prints the file estimate. No persistent dense LD or large
model-space dumps are written.

## Reporting

Reports include CS coverage, causal power, number/size/purity of CSs, runtime,
CARMA variant/causal removals, causal availability, errors, and stopping status.
Native CARMA budget_exhausted and stopping_unknown outputs are retained when
valid and labelled. Downstream RSS convergence does not imply CARMA convergence.

Primary comparisons require complete valid four-method/six-panel trajectories
per association dataset. Incomplete/error outcomes stay in all_fits.csv and
completion.json; report the matched denominator to expose attrition. Intervals
use 5,000 paired locus-bootstrap resamples, retaining all draws/conditions within
each locus. The 100 draws are not 100 independent LD loci.
CARMA-reference-mismatch.pdf/.png is generated when all planned fits are valid.
Normal export requires 2,400 saved valid fits; explicit provisional export allows
inspection of unfinished results/errors. No divergence experiment is included.
See VALIDATION.md for local checks and their limits.
