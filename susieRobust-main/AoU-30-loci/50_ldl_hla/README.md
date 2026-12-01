# HLA extension for the LDL real-data figure and SI table

This bundle runs **HLA only**, using the original full ±500 kb region and the
same ten nested reference draws as the 19 completed loci. It creates 93 fits:
three adjusted in-sample baselines, then 10 × 3 reference sizes × 3 methods.
It prepares everything needed to add HLA to the current **Figure 4**
(`LDL-silver-standard-by-signal-count.pdf`) and Supplementary Table 1.
It does not edit the manuscript or assume that HLA will converge.

## Resources: use a 64-GB Hail/Spark app

The previous run found **13,315 SNPs before screening-panel QC**. Its 5,000-SNP
limit stopped preparation before fitting. This extension allows up to 15,000
SNPs. There is no thinning, region narrowing, MAF change, or automatic machine upgrade.

Use a **64-GB-class machine for the app/driver that runs Python and R**;
increasing only separate Spark workers will not provide memory to these fits.
An `n2-highmem-8` has 8 vCPUs and 64 GiB; `n2-standard-16` also has 64 GiB if
high-memory types are not offered. Availability and total cluster charges depend
on the AoU app configuration. Machine specifications:
https://docs.cloud.google.com/compute/docs/general-purpose-machines

The launcher checks at least 56 GiB of effective host/container memory,
40 GiB currently available, and 25 GiB of free disk before starting workers.
Start with about 40 GiB free disk for comfortable headroom. It stops early on
the previous 16-GB app. These are planning safeguards, not a guarantee about
peak memory. All matrices remain float64. One 13,315² matrix is 1.32 GiB;
the existing conservative 20-matrix fitting estimate is 26.42 GiB.
The limits are 16 GiB for preparation and 36 GiB for dense fitting.

Only one preparation/model worker runs at a time. Python raw-LD calculations
retain the original two BLAS threads so RSS/IW and RSparsePro can verify exact
matrix hashes. R fits use up to four BLAS threads when the installed BLAS
supports it. No numerical optimizer settings are changed.

**This can take substantially longer than the other loci and may exceed one
night.** HLA has roughly four times as many SNPs as a typical earlier locus;
dense eigendecompositions/inversions are expensive. Workers have finite 6-hour
Hail deadlines and 12-hour LD/fit deadlines, with at most two attempts. A timed-out
or nonconverged fit is explicit, never counted as zero CS or silently omitted.
No reliable HLA elapsed-time estimate is available before the first fits run.

## Upload and start once

Use the Hail/Spark app with the same protected workspace access and R library
that ran the previous experiments. Keep the completed `ldl_many_loci10` folder
next to this new directory. Only its `config.json` is required locally: original
sample lists and frozen inputs are verified from the protected bucket.
If a new app has a different local disk, make this config and the pinned R
library available there; do not assume app-local folders are shared.

```bash
cd ~/workspace
unzip ldl_hla64.zip
cd ldl_hla64
bash start_overnight.sh --source-many ../ldl_many_loci10
```

Substitute the actual completed ten-replication folder if it has a different name.
Do not copy the old 16-GB configuration over the generated files.
Do not start this run while another analysis is using the same app.

Initialization checks the resources, pinned packages, original cohort and the
actual participant lists of all 30 nested panels before starting extraction.
Missing packages stop initialization; the bundle does not upgrade your managed
Python environment or automatically install R packages.

After “Started sequential batch”, closing the terminal does not stop the run.
Keep the app running: app shutdown/preemption still interrupts it. No code can
guarantee uninterrupted cloud execution. The same launch command resumes from
verified checkpoints after interruption. Original 19-locus results remain read-only.

## Progress, stopping, resuming

```bash
python3 run_overnight.py status
tail -n 40 overnight.log
```

Each phase has `batch_status.tsv` and `logs/`. The supervisor prints a heartbeat
at least once a minute; detailed numerical progress is in the active worker log.

```bash
# Stop at a worker boundary; the current fit may take time to finish.
python3 run_overnight.py stop
# Resume later with the same command used to start:
bash start_overnight.sh --source-many ../ldl_many_loci10
```

Locks prevent two launches of this bundle. Only its uniquely named Hail/YARN
applications are cleaned up. Previously committed outputs are checksum-verified.
Hail shutdown hangs after successful output commits are handled using receipts.

A successful run says **Overall: complete**, with `reports/completion.json`:

- `expected_total_fits`: 93; `converged_fits`: 93;
- `original_nested_draws_verified`: 30;
- `rsparsepro_reference_LD_hashes_verified`: 30;
- `baseline_exports.HLA_LDL`: `complete`; `complete`: true.

`finished_with_issues` requires inspection. Do not rerun automatically just to
obtain a desired number of signals: nonconvergence remains a reported outcome.

## What is computed and saved

1. Reuse the frozen LDL phenotype, cohort, covariate basis and QC definitions.
   Recompute HLA's covariate-adjusted marginal associations because the previous
   failed preparation did not commit a complete association artifact. No new
   phenotype processing, ancestry inference or PC calculation occurs.
2. Apply the same original screening-panel QC using the original screening ranks
   for 5,000 and 500 individuals. The unused screening LD matrices are omitted;
   the retained SNP universe is identical to what the original QC would produce.
3. Hail exports QC-filtered full-cohort genotypes to protected BED/BIM/FAM files.
   Chunked NumPy computes **only covariate-adjusted in-sample LD**. It validates
   all marginal association moments and allele frequencies and checkpoints every
   4,096 participants locally, every four chunks in the protected bucket.
4. Fit in-sample RSS and IW in separate processes, then fit both methods to raw
   LD for replications 1–10 of nested **5,000 > 1,500 > 500** individuals. These
   are the original draws (master seed 20261106), checked using actual participant
   IDs. References overlap the GWAS cohort by the original design. Raw reference
   LD has within-panel mean imputation and **no covariate regression**.
5. RSparsePro uses the saved adjusted baseline and the same thirty reference
   matrices. Reconstructed raw LD must match RSS/IW byte-for-byte before fitting.
   Reference LD matrices are discarded after fits; full-cohort adjusted LD is saved.
6. Export full-support in-sample RSS alpha, original PIPs, retained effect indices,
   all methods' CS memberships, all ten reference PIP vectors per setting,
   convergence/iterations, eta0/lambda, native RSparsePro tuning/fallback records,
   variant IDs/order, associations, hashes, and posterior regional PVE.

RSS is `susieR::susie_ss` with the same sufficient statistics as the other loci.
RSS/IW keep L_max=10, tol=1e-4, max_iter=2000, fixed residual variance=1,
coverage=.95, min_abs_corr=.5. IW keeps the original eta0 starts/bounds, lambda
bounds, optimizer starts and SER fallback. RSparsePro keeps the pinned native
source and K=10, maxite=100, eps=1e-5, native CS/PIP definitions and adaptive
variance parameters. No special HLA model tuning is performed. Fits at the
10-component cap remain visible in the reports.

HLA uses GRCh38 chr6:32,053,923–33,053,923, centered on rs35646996 from AoU's
2024 Extended Data Table 3 (https://pmc.ncbi.nlm.nih.gov/articles/PMC10937371/table/Tab3/).
This is SNP-based fine mapping of the local window, not classical HLA typing.

## Storage and files to download

Use the **same protected bucket**, under separate `hla64` run prefixes. The
completed SORT1 and original 18-locus runs are untouched. `run_root.txt` in each
phase and `reports/run_locations.json` identify the new roots.
`reports/hla_insample_locations.tsv` identifies the HLA baseline manifest/LD.
No full-cohort raw LD is saved.

At the top of this bundle after completion:

- **`ldl_hla64_summary.zip`** — fit/CS counts, convergence, pairing audit,
  regional PVE, resource/analysis documentation and storage locations.
- **`ldl_hla64_plot_data.zip`** — summary plus the full-support baseline RSS alpha,
  all PIPs/credible sets/associations and native method diagnostics needed for
  silver-standard coverage and power, the figure and the SI table.

```bash
ls -lh ldl_hla64_summary.zip ldl_hla64_plot_data.zip
cat reports/download_sizes.json
cat reports/completion.json
```

Download those two ZIPs after checking status and size. They are also backed up
under `exports/` in the new protected in-sample run. They exclude LD matrices,
genotypes, participant IDs and individual phenotype/covariate data. Nothing is
automatically downloaded to your computer.

After reviewing the results, HLA can be merged with the existing 19-locus local
results; no other locus needs refitting. Its in-sample RSS CS count determines
the signal-count group in Figure 4. If that count is zero, it can still appear
in the SI table but has no reference effects for the primary silver-standard
coverage/power summaries. Failures are not evidence of zero signal.

See `VALIDATION.txt` for local tests and the limits of validation. Actual HLA
fits, runtime, convergence and memory consumption cannot be checked locally.
