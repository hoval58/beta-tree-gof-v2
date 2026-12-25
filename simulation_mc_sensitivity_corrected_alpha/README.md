# Corrected-alpha Monte Carlo Beta-tree sensitivity study

This directory isolates the JMVA rerun that corrects the allocation of the
global significance level. No pre-existing code, result, figure, or manuscript
file is modified.

## Correction

The previous procedure passed `alpha = 0.10` to the weighted Bonferroni
allocation used by `BuildHist()`. Those rectangle levels summed to 0.10 for the
Beta-tree intervals. The Monte Carlo procedure reused the same levels for a
second Clopper–Pearson interval family, so that family also summed to 0.10. The
resulting union-bound guarantee was therefore at most 0.20.

The corrected wrapper passes `0.05` to `BuildHist()` and uses the resulting
identical per-rectangle levels for the Clopper–Pearson intervals. Each family
sums to 0.05 and the combined bound is 0.10. The `/2` in each `qbeta()` tail is
only the usual split for a two-sided interval; no further family-budget halving
is performed.

## Fixed experimental design

- `n = 2000`, global `alpha = 0.10`;
- family budgets `0.05` and `0.05`;
- `m/n = 1, 5, 10, 25, 50`;
- 1,000 outer replicates per condition in the full run;
- data seeds `1:B`;
- original MC base seeds `100000 + replicate_id` and the same recorded nested
  extension seeds;
- type I: data and reference both have `beta2 = 3`;
- power: data have `beta2 = 3`, reference has `beta2 = 3.8`.

## Reproduction

From the project root:

```text
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/validate_implementation.R
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/run_corrected_sensitivity.R --B=100 --tag=pilot_B100 --checkpoint-every=10
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/validate_run.R --B=100 --tag=pilot_B100 --previous-tag=pilot_B100
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/summarize_corrected_sensitivity.R --tag=pilot_B100 --previous-tag=pilot_B100
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/run_corrected_sensitivity.R --B=1000 --tag=full_B1000 --checkpoint-every=25
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/validate_run.R --B=1000 --tag=full_B1000 --previous-tag=full_B1000
Rscript simulation_mc_sensitivity_corrected_alpha/scripts/summarize_corrected_sensitivity.R --tag=full_B1000 --previous-tag=full_B1000
```

To resume an interrupted simulation invocation, rerun its command with
`--resume=true`. Completed outputs are never overwritten.

