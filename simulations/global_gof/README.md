# Global GOF simulation study

This study tests the fully specified null `N_2(0, I_2)` against location,
correlation, standardized heavy-tail, and moment-matched multimodal alternatives.
Only the repository's Beta-tree method is registered; no validated competitor
implementation was present in the repository.

From the `Clean code paper` directory, reproduce the study with:

```text
Rscript simulations/global_gof/validate_generators.R
Rscript simulations/global_gof/validate_method_adapter.R
Rscript simulations/global_gof/run_simulations.R 100 pilot_B100
Rscript simulations/global_gof/summarize_results.R pilot_B100
Rscript simulations/global_gof/run_simulations.R 1000 final_B1000
Rscript simulations/global_gof/summarize_results.R final_B1000
Rscript simulations/global_gof/validate_results.R final_B1000
Rscript simulations/global_gof/make_figures.R final_B1000
```

The final driver checkpoints each alternative/effect/sample-size block and skips
completed checkpoints on restart. Seeds depend on family, effect index, sample
size, and replicate, but not alpha; hence both alpha levels use the same data.
Summaries report exact Clopper--Pearson 95% Monte Carlo intervals and the usual
binomial Monte Carlo standard error.
