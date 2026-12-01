# V9 analysis plan

The primary cohort contains association datasets with valid outputs for all six methods and all six LD conditions. Nonconverged fits with valid PIPs/CSs remain in this cohort. Errors and missing attempts are summarized explicitly; separate available-only summaries are labeled as such.

Coverage = sum(number of reported CSs containing at least one original causal SNP) / sum(number of reported CSs).

Power = sum(number of distinct original causal SNPs in the union of reported CSs) / sum(L_true). Count a causal SNP once per fit even when multiple CSs capture it. An unavailable causal SNP contributes to the denominator and cannot count as captured through a correlated proxy. A zero-CS fit contributes zero hits and its full L_true denominator. Coverage is undefined when the pooled CS denominator is zero.

Auxiliary available-causal power uses sum(n_causal_available) instead; the availability ceiling is sum(n_causal_available)/sum(L_true). These do not replace primary power. Save full causal identities and panel-to-study maps. Do not select or redraw simulation cases based on availability or fitting performance.

All methods within one panel receive the same SNPs and v. Full in-sample fits use all study-eligible SNPs; reference fits use panel-available SNPs. Relative Frobenius distance compares R0 with the corresponding submatrix R_AA, normalized by ||R_AA||_F; report retained SNP counts alongside it.

Report pooled performance, performance by H, L_true and length, CS histograms (1, 2, 3-5, 6-10, >10), exact purity, runtime and iteration distributions, method-level errors/nonconvergence, and all IW initializations. No numeric calibration/speed claims are prespecified. Bootstrap 5,000 whole-locus samples within length strata, preserving all associations and conditions within a locus. Only 10 independent loci per length are used, so report uncertainty accordingly.

RSS_shrinkage fitting time includes estimate_s_rss and CS construction. Other timings include all native fitting/tuning/fallback within a reported fit, but exclude input/output and LD simulation. Record separate lambda estimation time. Iteration counts are algorithm-specific: IW totals sum starts; RSS uses its IBSS count; RSparsePro totals include native tuning attempts.

SER/single-effect fallback summaries use L_true in {2,3,5}, and only IW/IW100/RSparsePro; the three RSS variants do not receive a fallback curve.
