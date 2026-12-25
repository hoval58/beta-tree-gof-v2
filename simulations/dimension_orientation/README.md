# Beta-tree dimension, orientation, and ordering sensitivity

This isolated study uses the repository's unchanged Beta-tree construction to
measure sensitivity to dimension, orientation, and coordinate order under the
fully specified null `N_d(0,I_d)`. It contains no competitor GOF methods.

The core method is sourced from `beta_tree_functions.R`. The local adapter only
adds exact independent-standard-normal rectangle probabilities and diagnostics
(runtime, node count, maximum depth, and significant-region count). It retains
the existing split rule, deterministic coordinate cycling, Beta intervals,
weighted Bonferroni correction, stopping rule, rejection rule, and minimum node
size.

## Reproduce the completed study

Run from the `Clean code paper` directory with R 4.5 or later. The last argument
is the number of parallel workers; adjust it for the machine if needed.

```powershell
Rscript simulations/dimension_orientation/validate_dimension_orientation.R

Rscript simulations/dimension_orientation/run_dimension_orientation.R 100 pilot_B100 pilot 8
Rscript simulations/dimension_orientation/summarize_dimension_orientation.R pilot_B100

Rscript simulations/dimension_orientation/run_dimension_orientation.R 1000 final_null_B1000 null 8
Rscript simulations/dimension_orientation/run_dimension_orientation.R 1000 final_main_B1000 main 8
Rscript simulations/dimension_orientation/run_dimension_orientation.R 1000 final_permutation_B1000 permutation 8
Rscript simulations/dimension_orientation/run_dimension_orientation.R 1000 final_rotation_B1000 rotation 8

Rscript simulations/dimension_orientation/summarize_dimension_orientation.R final_B1000 final_null_B1000 final_main_B1000 final_permutation_B1000 final_rotation_B1000
Rscript simulations/dimension_orientation/plot_dimension_orientation.R final_B1000
Rscript simulations/dimension_orientation/validate_final_results.R final_B1000
Rscript simulations/dimension_orientation/write_manuscript_summary.R final_B1000
Rscript simulations/dimension_orientation/write_file_manifest.R
```

Completed checkpoints are skipped, so an interrupted run can be resumed with
the same command. A run label cannot be reused with a different mode or B.
Choose a new run label for any changed design so previous raw outputs are not
overwritten.

## Outputs

- Raw replicate rows and metadata: `results/dimension_orientation/raw/<run_label>/`
- Validation reports: `results/dimension_orientation/validation/`
- Aggregated tables and interpretation: `results/dimension_orientation/summaries/<study_label>/`
- PDF and 300-dpi PNG figures: `figures/dimension_orientation/<study_label>/`
- Exhaustive output manifest: `results/dimension_orientation/file_manifest.txt`

The final combined study has 103,000 raw rows and zero failures: 4,000 null
rows, 76,000 orientation/ordering rows, 20,000 paired permutation-position
rows, and 3,000 optional two-dimensional rotation rows.
