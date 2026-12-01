# Analysis plan

Primary plots compare RSS and IW across in-sample LD and N0 = 5000, 2500, 1000, 500, 250 at H = 1%. Pool all four true causal counts and all three locus lengths; also report each true causal count and length separately. In-sample LD is fit once, not duplicated for every reference size.

Use complete paired association datasets: all twelve method/LD results must be scoreable. Valid nonconverged results are scored. Terminal errors and missing results are reported separately, with available-only sensitivity summaries; never interpret incomplete output as a final comparison without inspecting missingness.

For dataset i, causal set C_i, and reported sets S_ik:

- Coverage = sum over i,k of 1{S_ik intersects C_i} / total reported sets.
- Power = sum over i of |C_i intersect union_k S_ik| / sum over i of |C_i|.
- Number of reported CSs = total reported sets / number of association datasets.

Each causal SNP is counted once per dataset in power, even if captured in several sets. Missing reference SNPs remain in C_i. A zero-set fit contributes all its causals to the power denominator and zero successes. Report available-causal power separately as a diagnostic, never as the primary power.

Uncertainty uses 5,000 locus-bootstrap draws (seed 20261106) within the three length strata, retaining all paired causal-count/draw/method/panel observations for each sampled locus. Recompute pooled ratios in every draw; report percentile 95% intervals. Five association realizations at a locus are not five independent LD replicates.

Report runtime mean, median, quartiles, totals, and nonconvergence by method and panel, including error counts. Fitting timers exclude LD generation and file I/O and include all IW starts and credible-set construction. Report selected and summed-over-start IW iterations separately; RSS contributes its recorded IBSS iterations. Save initialization selection/convergence frequencies, raw/fallback diagnostics, CS-size histograms, SNP availability, and matched-submatrix Frobenius distance.

For the study-size question, compare with existing v9 N=200000,H=1% results using the same estimands, filters, and methods. These are new simulated datasets, not a paired downsample of old v9. Also consider existing N=200000,H=0.1% descriptively: N*H/(1-H) is about 200 there versus about 202 for N=20000,H=1%, offering a roughly matched association-strength comparison. A sample-size change simultaneously changes association noise and realized study LD/ascertainment; distinguish these from a claim that only signal strength changed.
