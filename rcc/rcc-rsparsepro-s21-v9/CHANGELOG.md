# Revision history

## 2026-11-23: Gaussian effects in both experiments

This directory is the canonical, self-contained source for SI Experiments 1 and 2.

Experiment 1 now draws independent standard-normal relative effects after selecting
the same constrained causal sets, then applies the original exact regional PVE
scaling. Previously it used equal positive relative effects. Locus generation,
causal rejection sampling, all seeds, association noise, fitting settings and
method implementations are unchanged. Experiment 2 already used Gaussian effects;
its data-generating algorithm is unchanged. The complete design remains 500
association datasets and 4,000 method fits.

The separate `rcc-s21-exp1-gaussian` bundle supports the ongoing paired rerun of
Experiment 1 against original RCC fingerprints. It uses the same Gaussian-effect
rule as this combined source. The combined source does not require earlier run
files, making it suitable for a fresh reproduction of both experiments.

The run ID and exported ZIP name now include `gaussian`, separating this revision
from previous results. No production fits were rerun or imported during this
source update. The original equal-effect upload archive and historical validation
records were preserved separately in the project's `rcc/archive/` directory.

An optional environment-reuse helper validates the earlier Python/R environment,
package provenance, function hashes and fitting settings before linking to it.
This avoids reinstalling the same software. Fresh installation remains supported.

Experiment 2 reporting now includes a fourth panel for native single-effect
fallback in default and relaxed RSparsePro, with paired locus-bootstrap
intervals. This reporting-only change does not alter any fitted model.
