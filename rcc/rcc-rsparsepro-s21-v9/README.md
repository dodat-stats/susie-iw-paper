# Section S2.1: RSparsePro correlation restriction (Gaussian effects)

This is the canonical combined source for **Experiments 1 and 2**. The 23 November 2026 revision changes Experiment 1 from equal positive to Gaussian relative effects. Experiment 2 is unchanged. The separate `rcc-s21-exp1-gaussian` bundle is a paired rerun tool for the existing study; this combined bundle is self-contained and requires no previous results.

Use a fresh directory when installing this revision on a machine that already has an older run. Its distinct run ID is `s21_v9_gaussian_r20_1Mb_d5_h005`. Do not replace code underneath active jobs. It does not import or overwrite the earlier results.


This separate RCC bundle reruns **both experiments**, using four methods: SuSiE-RSS, SuSiE-IW, default RSparsePro, and relaxed RSparsePro. It contains the simulation, pinned method sources, setup, Slurm submission, checkpointing, reporting, and figure scripts. It does not reuse the earlier SI results or modify the manuscript. Generic Python/R dependencies are installed during setup; this is not an offline software distribution.

## Simulation design

Both experiments share 20 independently simulated 1-Mb EUR loci, using the v9 OutOfAfrica_2T12 demography and genealogy settings. Each locus has N=200,000 study individuals and a disjoint pool of 5,000 reference individuals. Smaller reference panels are nested prefixes of the randomly ordered reference pool. Regional PVE is h²=0.005 throughout. There are five independently sampled causal architectures and association-noise draws per design and causal count at each locus. Methods and reference sizes share the same association data within each draw.

| Experiment | Causal selection | L_true | Effects before PVE scaling | Supplied LD | Association datasets | Fits |
|---|---|---:|---|---|---:|---:|
| 1A | All causal pairs have absolute correlation <0.2 | 2, 3 | Independent standard normal | In-sample | 200 | 800 |
| 1B | 0.2 < maximum absolute causal-pair correlation <0.5 | 2, 3 | Independent standard normal | In-sample | 200 | 800 |
| 2 | Uniform, unrestricted causal SNP sampling | 3 | Independent standard normal | In-sample; N0=5000,2500,1000,500,250 | 100 | 2400 |
| Total | | | | | 500 | 4000 |

For correlated triples, **at least one pair** exceeds 0.2 and **every pair** is below 0.5. This does not require all three pairs to exceed 0.2. Pairs/triples are sampled uniformly without replacement, rejecting configurations outside the specified condition. After 100,000 unsuccessful proposals the task stops with an existence diagnostic; it never changes the condition or silently replaces the locus.

Effects refer to standardized genotypes. Both experiments draw independent standard-normal relative effects before applying a common scaling to the target regional PVE. Given the study correlation matrix R and a sparse relative-effect vector a, beta = a sqrt[h² / ((1-h²) a'Ra)]. Residual variance is one, so beta'R beta / (1 + beta'R beta) = h² exactly. Association statistics are v = R beta + epsilon, epsilon ~ N(0,R/N), and z = sqrt(N) v, as in v9. Experiment 2 uses separate seeds and association draws from Experiment 1. Five draws at a locus are not five independent LD replicates.

## v9 filtering and method settings

The genealogy, genotype extraction/filtering, association scale, and R fitting implementation are inherited from `rcc-finemapping-v9-susieRobust9015`. Study SNPs must be biallelic single-mutation, non-silent sites, with study MAF >=0.01 and nonzero study genotype variance. There is no SNP cap or LD pruning. Each reference drops only its own zero-variance SNPs; there is no reference MAF threshold and no intersection across panels.

Causal SNPs are drawn from the study-eligible universe **before** reference filtering. Missing causal SNPs are not redrawn. Effects, full-study marginal associations, and PVE are not recomputed after a panel loses SNPs. The panel receives the retained entries of the original association vector. Stable study indices and explicit panel-to-study maps are retained. Primary power includes all original causal SNPs in its denominator; available-causal power and the availability ceiling are auxiliary diagnostics.

- **SuSiE-RSS:** susieR 0.16.6, pinned source commit in `packages/provenance.json`; L_max=10, supplied LD without ridge, 100 iterations, tolerance 1e-4.
- **SuSiE-IW:** susieRobust 0.0.0.9015, commit 70136c0; L_max=10, eta0 starts 100,1000,5000,10000, **200 iterations per start**, tolerance 1e-4; native multistart selection and v9 fallback settings.
- **RSparsePro:** unchanged upstream source at commit 5990896; original adaptive tuning, K=10, maxite=100, eps=1e-5, minldthres=0.7, maxldthres=0.2, eincre=1.5, varemax=100, varemin=0.001.
- **Relaxed RSparsePro:** identical source and arguments, except maxldthres=1.0. The ordering check, within-set purity check, variance escalation, and native single-effect fallback remain active. This is not a fixed-zero-variance version.

CS target coverage is 0.95. SuSiE sets receive the v9 exact minimum-absolute-correlation purity threshold 0.5. Both RSparsePro variants retain their native sets without an additional SuSiE purity filter. The diagnostic wrapper records every native training attempt, including variance, K, iterations, convergence, ordering, between-lead correlation, and within-set correlation. It does not change adaptive_train. Both wrappers are tested against direct upstream calls.

## Environment setup

For a fresh installation, run `bash setup.sh`. It loads the configured RCC modules, installs the pinned packages and validates the environment. If the earlier completed bundle is available, use `bash reuse_environment.sh /path/to/previous/bundle` instead; it validates and reuses those packages without installing them. Keep that previous directory in place. Subsequently activate with `source setup.sh --activate`; do not run the installer against the shared environment. Generic command examples are in RUN_COMMANDS.txt. RCC account/partition settings are in config.json and can be overridden at submission; adapt these to your institution.

## RCC execution and recovery

See **RUN_COMMANDS.txt** for upload, setup, submit, monitor, resume, export, and download commands. One array has 20 locus jobs, at most 20 concurrent. Each job runs both experiments at its locus (25 association datasets, 200 fits) with one CPU, 48 GB, and a 24-hour wall limit. A dependent report job runs after all array elements end, even if some failed, and records completion explicitly. Resource limits are requests, not guarantees of completion; `--time`, `--mem`, and `--concurrency` override them.

Dense LD and eigendecompositions live only in node-local scratch. Each completed method is checkpointed immediately into an append-only task archive, with an atomic index and checksums. The original truth and posterior summaries are retained inside archives. A resumed locus reconstructs its LD with the original seeds and verifies fingerprints, then skips saved methods. A completed locus is skipped without LD regeneration. `--missing-only` resubmits unfinished loci after earlier jobs from this bundle have ended. Terminal method errors are recorded outcomes and are not silently retried; fixing scientific code/configuration after work begins requires a new run_id. Do not delete live lock files.

The production design has about 2,052 persistent result/log/metadata files, excluding installed libraries and extra logs from repeated submissions. Dense LD matrices are not retained. Actual disk usage depends on the number of SNPs and posterior archive sizes.

## Reports and figures

The internal pipeline name `reference_size` contains **both SI experiments**; this label does not mean only Experiment 2 ran. After completion, the downloaded ZIP contains `reference_size/report/` with:

- `RSparsePro-oracle-boxplots.pdf/.png`: clean 2x2 panels A1/A2 (low correlations), B1/B2 (correlated causals), showing CS coverage and causal power. Each box summarizes 20 locus-level ratios pooling the five L=2 and five L=3 draws. No means, individual points, or outliers are drawn. A locus reporting no CS has undefined coverage and is omitted from that coverage box only; its power remains zero and its counts remain in the tables.
- `RSparsePro-reference-mismatch.pdf/.png`: reported CS count, CS coverage, causal power and default/relaxed RSparsePro fallback frequency versus in-sample LD and all five reference sizes, with the Figure 1 style and 95% intervals from 5,000 paired locus bootstrap resamples.
- `all_fits.csv`, `credible_sets.csv`, `performance_long.csv`, `performance_pooled_L.csv`, and locus-level boxplot data.
- `causal_configurations.json`, `causal_availability*.csv`, LD diagnostics, `iw_initializations.csv`, `rsparsepro_tuning.csv`, tuning/rejection summaries, runtime summaries, and completion/provenance metadata.

Coverage is the fraction of reported sets containing at least one causal SNP. Power is the fraction of distinct original causal SNPs captured by the union of reported sets; repeated capture counts once. Summary coverage pools CS counts, not per-fit coverage ratios. Valid nonconverged fits are retained and flagged. Primary tables use complete valid method/LD trajectories within each association dataset. Figures are generated only when all planned fits are present and valid. The result exporter rejects incomplete/error-containing runs unless `--allow-provisional` is explicitly supplied.

## Interpretation

This design tests sensitivity to the **reported lead-variant** correlation restriction. That restriction is not literally a prohibition on every underlying correlated causal pair, because credible-set leads need not equal the true causals. Compare power, coverage, set count, tuning paths, and fallback rates before drawing conclusions. Failure to recover power after relaxation can reflect other retained checks or fitting behavior; this experiment does not alter or resolve the ordering check. Similarly, apparent agreement with SuSiE-RSS under mismatch is empirical, not mathematical equivalence. Final zero mismatch variance can arise after a single-effect fallback, so interpret it alongside the full tuning path and final K. Initial checks can fail simultaneously; their diagnostic counts are not mutually exclusive causal explanations.

See VALIDATION.md for local checks and their scope. The full combined Gaussian-effects design must still be run on RCC. Existing Experiment 2 results remain scientifically unchanged by this revision.
