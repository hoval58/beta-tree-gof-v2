# Spatially localized alternatives

This isolated experiment uses the repository's unchanged `BuildHist()` Beta-tree
construction and weighted-Bonferroni intervals.  `beta_tree_adapter.R` only
returns diagnostics that the core scalar-score entry point does not return.  It
uses the paper's existing minimal-by-strict-inclusion definition.

The data distribution is

`(1 - epsilon) Uniform([0,1]^2) + epsilon Uniform(A)`.

All region definitions are in `config.R`.  Seeds depend only on study, region,
sample size, epsilon, and replicate, so requesting another summary never changes
the simulated data.  Checkpoints are one configuration each and are skipped on
restart.

Run from the `Clean code paper` directory:

```text
Rscript simulations/localized_alternatives/validate_localized_experiment.R
Rscript simulations/localized_alternatives/run_localized_simulations.R 100 pilot_B100 fixed
Rscript simulations/localized_alternatives/summarize_localized_results.R pilot_B100
Rscript simulations/localized_alternatives/validate_run_results.R pilot_B100

Rscript simulations/localized_alternatives/run_localized_simulations.R 1000 final_B1000 fixed
Rscript simulations/localized_alternatives/summarize_localized_results.R final_B1000
Rscript simulations/localized_alternatives/validate_run_results.R final_B1000
Rscript simulations/localized_alternatives/plot_localized_results.R final_B1000

Rscript simulations/localized_alternatives/run_localized_simulations.R 200 region_size_B200 region_size
Rscript simulations/localized_alternatives/summarize_localized_results.R region_size_B200
Rscript simulations/localized_alternatives/validate_run_results.R region_size_B200

Rscript simulations/localized_alternatives/run_localized_simulations.R 1000 local_sqrt_n_B1000 local_sqrt_n
Rscript simulations/localized_alternatives/summarize_localized_results.R local_sqrt_n_B1000
Rscript simulations/localized_alternatives/validate_run_results.R local_sqrt_n_B1000
Rscript simulations/localized_alternatives/plot_sensitivity_results.R region_size_B200 local_sqrt_n_B1000
Rscript simulations/localized_alternatives/make_manuscript_summary.R final_B1000 region_size_B200 local_sqrt_n_B1000
```

The region-size analysis is deliberately a smaller `B=200` sensitivity run
because duplicating the full main grid over three regions substantially increases
runtime.  The main and local-root-n experiments use `B=1000`.
