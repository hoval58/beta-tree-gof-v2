# Fully specified Gaussian-null GOF comparison

This directory contains the isolated comparison of the existing Beta-tree test with Projection-CvM, KSD, and Energy for the single fully specified null `N2(0,I2)`. It does not modify the Beta-tree implementation.

## Reproduction

Run these commands from the `Clean code paper` directory with R 4.5 or later.

```powershell
Rscript simulations/gof_comparison/validate_competitor_methods.R
Rscript simulations/gof_comparison/build_null_calibration.R 1999 pilot_M1999
Rscript simulations/gof_comparison/run_comparison.R 100 pilot_B100 pilot pilot_M1999 1000 3
Rscript simulations/gof_comparison/summarize_comparison.R pilot_B100

Rscript simulations/gof_comparison/build_null_calibration.R 9999 final_M9999 pilot_M1999
Rscript simulations/gof_comparison/run_comparison.R 1000 final_B1000 full final_M9999 1000 6
Rscript simulations/gof_comparison/summarize_comparison.R final_B1000
Rscript simulations/gof_comparison/plot_comparison.R final_B1000
Rscript simulations/gof_comparison/write_manuscript_summary.R final_B1000
```

The `steinsampling` package is installed in the project-local `simulations/gof_comparison/library` directory. To recreate that installation if needed:

```powershell
Rscript -e "dir.create('simulations/gof_comparison/library', recursive=TRUE, showWarnings=FALSE); install.packages('steinsampling', lib='simulations/gof_comparison/library', repos='https://cloud.r-project.org')"
```

The run driver is checkpointed by alternative/effect/sample-size configuration and skips completed checkpoints when rerun with the same label. Use a new run label for a substantively different calibration or tuning choice; existing outputs are not overwritten by the commands above.

## Output locations

- Raw replicate-level results and run/session metadata: `results/gof_comparison/raw/<run_label>/`
- Independent null calibration banks: `results/gof_comparison/calibration/<calibration_label>/`
- Aggregated results, size/runtime tables, validation, and manuscript summary: `results/gof_comparison/summaries/<run_label>/`
- Main and supplementary figures: `figures/gof_comparison/<run_label>/`
- Method unit/validation report: `results/gof_comparison/validation/`

The original Beta-tree rows are imported from `results/global_gof/raw/final_B1000/global_gof_raw_final_B1000.rds`. Observed matrices were not saved by that study, so the comparison reconstructs them exactly from the original generators and deterministic seeds and records a dataset fingerprint on every method row.
