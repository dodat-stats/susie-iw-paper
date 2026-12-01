# RCC fine-mapping v9

Two experiments with study-defined SNP ascertainment, panel-specific SNP availability, and six methods: unregularized RSS, RSS with fixed lambda=0.001, RSS with estimated shrinkage, SuSiE-IW, SuSiE-IW100, and RSparsePro. This is a separate run; v8 results are not overwritten or reused as fits.

## Design

| Setting | Value |
|---|---|
| Loci | 10 independent loci at each of 1, 1.5 and 2 Mb; 30 per experiment, 60 total |
| Study | 200,000 diploid individuals |
| Reference-size panels | 5,000, 2,500, 1,000, 500, 250; nested, disjoint from the study |
| Population-divergence panels | T=1, 100, 150, 200, 250 generations; 5,000 individuals per reference population |
| True effects | L_true=1, 2, 3, 5; no causal-correlation restriction |
| Regional PVE | H=0.001, 0.005, 0.01 |
| Association draws | Five independent causal/effect/noise draws per locus x L_true x H |
| Recombination / mutation | 1e-8 / 2.36e-8 per base per generation |
| Fitted components | L=10 |
| RSS iterations / tolerance | 100 / 1e-4 absolute ELBO change |
| IW iterations / tolerance | 200 per initialization / 1e-4 package convergence criterion |
| IW starts | 100, 1000, 5000, 10000; IW100 starts only at 100 |
| Software | susieR 0.16.6; susieRobust 0.0.0.9015 (70136c0); pinned RSparsePro |

Each experiment contains 1,800 association datasets. Each receives six LD conditions (five reference plus in-sample) and six methods: **64,800 fits per experiment, 129,600 total**. There are 600 task archives per experiment. The optional panel-filtered in-sample RSS diagnostic is not included.

Use the same EUR OutOfAfrica_2T12 demography and ancestry/mutation/split seed namespaces as v8. The reference-size model retains catalog migration. Divergence branches share EUR growth with no migration until their mergers. The ancestry algorithm uses 100 recent DTWF generations, then Hudson; the demographic history continues across the algorithm switch. The common SNP universe has changed, so identical causal configurations or association vectors to v8 are not claimed.

## SNP filtering and association generation

1. Retain complete biallelic, single non-silent mutation SNPs with study MAF >=1% and nonzero study dosage variance. Keep every eligible SNP, with no SNP cap or LD pruning.
2. Define the causal sampling universe using those study SNPs, before reference filtering.
3. Each reference panel removes only its own zero-variance dosage columns. No extra reference MAF threshold or global panel intersection is used.
4. Generate full-study associations, then subset them for each panel. Do not redraw missing causal SNPs, recompute associations from the remaining effects, or rescale effects after filtering.

For every locus/L_true/H/draw, independently choose causal SNPs uniformly without replacement, draw iid normal relative effects a, and generate:

    b = a * sqrt(H / ((1-H) * a'R*a))
    v = R*b + epsilon, epsilon ~ N(0, R/N)
    z = sqrt(N)*v

Residual variance is one; hence b'Rb/(1+b'Rb)=H. Each H has independent causal SNPs, effects and noise. All methods and reference conditions are paired within one realization. If M is the set of omitted SNPs and A is available, v_A still includes R_AM*b_M.

`panel_indices.json` and variant IDs map each panel to the study universe. Archived PIP tables contain both zero-based panel and study indices. CS JSON contains both `sets` (panel indices) and `study_sets` (study indices). Evaluation and report CS indices use study indices. Compact R/RSparsePro posterior objects also retain the map. SNP shortages fail with an audit rather than triggering a redraw.

## Fitting

The three RSS variants use the same `susie_ss` settings and differ only in their working LD matrix:

- RSS: R0 directly, no ridge.
- RSS_weak: 0.999*R0 + 0.001*I, also for its in-sample benchmark.
- RSS_shrinkage: (1-lambda_hat)*R0 + lambda_hat*I. Estimate lambda_hat separately per dataset/panel with `estimate_s_rss(z=sqrt(N)*v, R=R0, method="null-mle")`; use it directly with no additional floor. Omit n in this estimator because these z are already Gaussian score-scale quantities; supplying n would apply an unwanted Wald/PVE adjustment.

Fit with XtX=N*Rfit, Xty=N*v, yty=N, n=N, residual_variance=1, estimate_residual_variance=FALSE, standardize=FALSE, estimate_prior_variance=TRUE, estimate_prior_method="optim", initial scaled prior variance=0.2, refine=FALSE. Here yty is a working likelihood constant, not a simulated phenotype sum of squares. This is ordinary RSS using a shrunk matrix, not the different `susie_rss_lambda` likelihood. Save estimated/used lambda and its estimation time.

All SuSiE methods use 95% CSs and exact minimum absolute correlation >=0.5 in the original supplied LD, before shrinkage. RSparsePro retains its native reporting thresholds and receives sqrt(N)*v, not Wald z. Its original tuning and fallback remain unchanged.

IW chooses the highest core ELBO among converged starts; if none converges, the highest finite ELBO is returned with nonconvergence recorded. Native SER fallback is enabled; no restarts. IW100 means eta0 initialized to 100, not an iteration limit. Both IW variants receive 200 iterations per start.

## Reporting and storage

Primary coverage pools captured CS counts over all reported CSs. Primary power pools distinct captured causal SNPs over all originally simulated causal SNPs, including causal SNPs unavailable in a reference panel. Valid nonconverged fits are scored. Missing fits and terminal errors are reported separately; primary plots use complete method/LD trajectories. Bootstrap intervals resample loci within length strata, keeping all draws/settings at each locus together.

Also report SNP retention, causal availability and its resulting power ceiling, auxiliary power among available causal SNPs, relative Frobenius distance on matching SNP subsets, runtime, iterations, nonconvergence, IW initialization diagnostics, and CS size histograms. Learned-RSS runtime includes lambda estimation. The core runtime excludes input/output, LD generation and process startup. Fallback summaries exclude L_true=1 and include only IW, IW100 and RSparsePro.

About **4,752 experiment files** are budgeted, excluding installed software, the upload bundle, repeated submission logs, and manually extracted cases. The 1,200 task archives each use one .pack/.json/.lock triplet. Each method is durably checkpointed inside its task pack; no persistent per-fit directories are created.

**No LD matrices, eigenvectors, genotype matrices or trees are retained on project storage.** All such arrays live in node-local scratch and are deleted after a locus job. Small SNP maps, variant summaries, seed/configuration records and LD fingerprints are retained. Resume regenerates LD and verifies fingerprints before fitting missing attempts. Completed fits, including terminal errors/nonconvergence, are immutable. No competing submission of this bundle is allowed while a previous one is active.

## Upload and run

`RUN_COMMANDS.txt` contains complete local/RCC commands, using tmux during setup so a disconnected laptop does not stop installation/submission. Destination: `/path/to/project/`.

The configured cap is 32 concurrent locus jobs; there are only 30 loci per experiment, so at most 30 run together. Stages are sequential: reference loci -> reference report -> divergence loci -> divergence report. Requests are one CPU, 48 GB and 24 hours per locus. Slurm may start fewer jobs when resources are unavailable. Reports run after failed or timed-out jobs too and disclose incompleteness. There is no fixed walltime guarantee.

Pinned source archives are bundled. The previous RCC GCC-8 repairs are retained (`-include math.h` for susieR; `-lstdc++fs` for GCC<9) without editing personal/system Makevars. Setup needs internet for dependencies; compute jobs run offline. Activate with `source setup.sh --activate` after a new login. Do not edit scientific code/configuration or replace packages after submission.

Safe during the run:

    python check_progress.py
    python runtime_summary.py

After all jobs from this bundle end, resume missing fits:

    python submit_pipeline.py --missing-only --concurrency 32 --time 36:00:00

After both report jobs finish:

    python export_results.py

The export is `v9_results.zip` plus checksum and contains reports/configuration, not LD or posterior packs. Use `--allow-provisional` for an explicitly incomplete snapshot. Full posteriors remain in compact RCC archives for later case inspection.

## Validation

See `VALIDATION.md` for checks actually executed. Core setup tests cover method arguments, score scaling, SNP mapping and missing-causal denominators, independent H draws, storage crash recovery, scheduling, pinned archives, and report generation. Optional isolated pipeline tests do not modify production settings:

    python tests/smoke_pipeline.py
    python tests/full_size_smoke.py

References: Zou et al. (2022), https://doi.org/10.1371/journal.pgen.1010299; the estimated-shrinkage helper is https://stephenslab.github.io/susieR/reference/estimate_s_rss.html. Original demographic references are in `DEMOGRAPHY_REFERENCES.bib`.
