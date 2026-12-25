# Localized-alternative global GOF comparison

This isolated experiment compares Beta-tree, Projection-CvM, KSD, and Energy
global rejection power for

`(1-epsilon) U([0,1]^2) + epsilon U([0.65,0.85]^2)`

at `n=500`, `alpha=0.05`, and epsilon in
`0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10`.

The scripts reuse:

- exact localized datasets/seeds and replicate-level Beta-tree results from
  `results/localized_alternatives/raw/final_B1000`;
- the established competitor implementations in `simulations/gof_comparison`;
- the existing `n=500`, `final_M9999` Projection-CvM and Energy calibration
  distributions; and
- `steinsampling` 0.1.2 with 1,000 centered multinomial KSD bootstraps.

Competitors receive the exact coordinate-wise `qnorm` transformation, with an
explicit error if a generated coordinate is at 0 or 1. No clipping is performed.
Pilot diagnostics compare the uniform- and Gaussian-scale Beta-trees region by
region without changing the core implementation.

The queued execution order is:

```powershell
Rscript simulation_localized_comparison/scripts/run_localized_comparison.R 50 pilot_B50 10 1000 true
Rscript simulation_localized_comparison/scripts/validate_localized_comparison.R pilot_B50 50
Rscript simulation_localized_comparison/scripts/summarize_localized_comparison.R pilot_B50

# Only after pilot validation passes:
Rscript simulation_localized_comparison/scripts/run_localized_comparison.R 1000 final_B1000 10 1000 false
Rscript simulation_localized_comparison/scripts/validate_localized_comparison.R final_B1000 1000
Rscript simulation_localized_comparison/scripts/summarize_localized_comparison.R final_B1000
Rscript simulation_localized_comparison/scripts/plot_localized_comparison.R final_B1000
```

Every epsilon has its own resumable checkpoint. Completed raw, summary, figure,
validation, and session-information files are kept under this directory and the
scripts refuse to overwrite completed outputs.
