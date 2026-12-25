# Contiguous Gaussian location alternatives

This isolated study addresses location alternatives
`N_2((c/sqrt(n),0), I_2)` for `n = 250, 500, 1000` and `c = 0,1,2,3,4`.
No pre-existing script, method, result, figure, or manuscript file is modified.

## Reused components

- `BuildHist()` and the analytic Gaussian-null `run_beta_tree()` adapter;
- the existing 64-direction Projection-CvM implementation;
- KSD with Gaussian RBF, squared median distance, U-statistic, and 1,000
  centered multinomial bootstraps;
- the fixed-null energy statistic with analytic Gaussian expectations;
- the `final_M9999` Projection-CvM and Energy calibration bank (9,999 null
  statistics per sample size);
- deterministic seed management and six-worker PSOCK parallelization;
- the existing B=1000 null results for `c=0`;
- established method colors, point symbols, and line types.

For positive `c`, the seed uses the matching location-family effect index from
the previous study, while the newly generated shift is exactly `c/sqrt(n)`.
No power result is interpolated or reused.

## Reproduction

From the project root:

```text
Rscript simulation_contiguous_alternatives/scripts/run_contiguous_simulation.R 50 pilot_B50 6 1000
Rscript simulation_contiguous_alternatives/scripts/validate_contiguous_run.R pilot_B50 50
Rscript simulation_contiguous_alternatives/scripts/summarize_contiguous.R pilot_B50

Rscript simulation_contiguous_alternatives/scripts/run_contiguous_simulation.R 1000 final_B1000 6 1000
Rscript simulation_contiguous_alternatives/scripts/validate_contiguous_run.R final_B1000 1000
Rscript simulation_contiguous_alternatives/scripts/summarize_contiguous.R final_B1000
Rscript simulation_contiguous_alternatives/scripts/plot_contiguous.R final_B1000
```

The runner checkpoints every `(c,n)` configuration and skips completed
checkpoints. Completed combined outputs are never overwritten.

