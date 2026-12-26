# Reproduction Guide

This guide describes how to reproduce the numerical results, simulation studies, figures, and applications presented in:

**[Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model](https://arxiv.org/abs/2606.29021)**  
Valérie N. P. Ho and Guenther Walther

The repository provides the reusable implementation, experiment scripts, saved numerical results, calibration inputs, and figure assets.

Readers interested in applying the Beta-tree methodology to their own data should first consult the [User Guide](USER_GUIDE.md).

## Contents

- [Getting started](#getting-started)
- [Reproduction workflows](#reproduction-workflows)
- [Reproducing tables](#reproducing-tables)
- [Reproducing figures](#reproducing-figures)
- [Reproducing the illustrative examples and applications](#reproducing-the-illustrative-examples-and-applications)
- [Simulation studies](#simulation-studies)
- [Mapping to the supplementary material](#mapping-to-the-supplementary-material)
- [Important notes on saved results](#important-notes-on-saved-results)
- [Computational environment](#computational-environment)
- [Scope and limitations of reproducibility](#scope-and-limitations-of-reproducibility)

## Getting started

Clone or download the repository and set your working directory to the repository root.

All commands and repository paths in this guide are relative to the repository root.

The reusable implementation can be loaded in R using:

```r
source("R/load_beta_tree.R")
```

The core GOF procedure requires only base R when rectangle probabilities are supplied by the user.

Additional packages are required for particular examples, competing procedures, and applications. See [Computational Metadata](COMPUTATIONAL_METADATA.md) for experiment-specific dependencies, historical package versions, and computational requirements.

## Reproduction workflows

Three workflows are available, depending on the intended use of the repository.

| Workflow | Purpose | Computational requirements |
|---|---|---|
| Quick demonstration | Learn how to use the Beta-tree procedure and check the implementation | Low |
| Reproduction from saved results | Recalculate numerical summaries and regenerate tables and figures | Generally low |
| Simulation regeneration | Generate new simulation datasets and repeat the numerical experiments | Experiment-dependent; potentially substantial |

### 1. Quick demonstration

The [examples/](../examples/) directory contains five standalone examples illustrating the principal functions.

For example, from a terminal:

```sh
Rscript examples/01_exact_gaussian.R
Rscript examples/02_exact_uniform_square.R
Rscript examples/03_monte_carlo_null.R
Rscript examples/04_minimal_rectangles.R
Rscript examples/05_mixture_selection.R
```

To run the unit and regression tests:

```sh
Rscript tests/run_tests.R
```

Install `mvtnorm` before running the complete collection of examples and tests.

These commands do not launch the research simulation studies.

### 2. Reproduction from saved results

This workflow is recommended for readers who wish to inspect the numerical results reported in the paper without repeating computationally expensive experiments.

First, check the available saved results:

```sh
Rscript scripts/validate_saved_results.R
```

The validation utility checks supported result sets and writes newly calculated summaries and validation reports to separate output directories.

The following commands regenerate supported tables and figures:

```sh
Rscript scripts/reproduce_tables.R reproduced_results/tables_run1
Rscript scripts/reproduce_figures.R reproduced_results/figures_run1
```

The reproduction utilities use existing saved results rather than launching simulation runners.

Use a new output directory for each run. These utilities are designed to avoid overwriting existing reproduction outputs.

Additional table- and figure-specific commands are provided below.

### 3. Simulation regeneration

The simulation runners generate new datasets, apply the relevant goodness-of-fit procedures, and calculate the corresponding performance measures.

Each experiment has its own configuration and execution scripts. The experiment directories contain the relevant settings and supporting utilities.

Before launching an experiment:

- Review the sample sizes, parameter configurations, and number of replicates.
- Install the required R packages.
- Check the random seed and parallelization settings.
- Inspect the output directory and overwrite behavior.
- Consider the computational requirements.

There is no single command that launches all simulation studies.

Some original experiment scripts execute computations when sourced. Inspect these scripts before running them, particularly if your goal is only to demonstrate the reusable functions or regenerate results from saved outputs.

## Reproducing tables

### Main manuscript and supplementary tables

The numerical contents of main Tables 1–3 and supplementary Tables S1–S16 can be reconstructed from the saved simulation results using:

```sh
Rscript scripts/reproduce_stage5b_tables.R reproduced_results/paper_tables_run1
```

The utility exports numerical results in CSV and LaTeX formats.

For the dimension, orientation, ordering, and tree-sensitivity experiments, the utility also aggregates saved replicate-level results and checks the resulting summaries against the stored summaries.

The CSV outputs retain the numerical precision available in the saved results. The generated LaTeX files contain the corresponding numerical data but do not necessarily reproduce the manuscript's exact table layout or table-specific rounding.

Main Table 4 is reproduced separately using the insurance application command described below.

### Main manuscript tables

| Table | Description | Result source |
|---|---|---|
| Table 1 | Empirical type-I error of competing GOF procedures | `results/gof_comparison/` |
| Table 2 | Detection power and localization accuracy | `results/localized_alternatives/` |
| Table 3 | Monte Carlo sample-size sensitivity | `simulation_mc_sensitivity_corrected_alpha/results/` |
| Table 4 | GOF scores for fitted copula models | Insurance application using `copula::loss` |

### Supplementary tables

| Table | Description | Result source |
|---|---|---|
| S1 | Empirical type-I error at significance level 0.10 | `results/gof_comparison/` |
| S2 | Localization precision and recall | `results/localized_alternatives/` |
| S3 | Sensitivity to the size of the region of departure | `results/localized_alternatives/` |
| S4 | Shrinking localized alternatives | `results/localized_alternatives/` |
| S5 | Effect of dimension | `results/dimension_orientation/` |
| S6 | Effect of departure orientation | `results/dimension_orientation/` |
| S7 | Rotation sensitivity | `results/dimension_orientation/` |
| S8 | Coordinate ordering | `results/dimension_orientation/` |
| S9 | Paired coordinate permutation experiment | `results/dimension_orientation/` |
| S10 | Tree complexity, runtime, and empirical type-I error | `results/tree_sensitivity/` |
| S11 | Full-tree versus leaf-only testing under global alternatives | `results/tree_sensitivity/` |
| S12 | Full-tree versus leaf-only testing under localized alternatives | `results/tree_sensitivity/` |
| S13 | Localization performance of full-tree and leaf-only procedures | `results/tree_sensitivity/` |
| S14 | Tree-depth sensitivity in higher dimensions | `results/tree_sensitivity/` |
| S15 | Monte Carlo sample-size sensitivity | `simulation_mc_sensitivity_corrected_alpha/results/` |
| S16 | Gaussian mixture candidate-range sensitivity | `results/mixture_candidate_sensitivity/` |

The experiment-specific directories contain additional numerical summaries and supporting information beyond the tables presented in the paper.

## Reproducing figures

### Main manuscript figures

| Figure | Description | Reproduction method |
|---|---|---|
| Figure 1 | Gaussian goodness-of-fit illustration | Original plotting code and random seed |
| Figure 2 | Localization in the Gaussian example | Original plotting code and random seed |
| Figure 3 | Localization under localized alternatives | Saved figure asset and localized simulation workflow |
| Figure 4 | Overlapping Gaussian mixture illustration | Representative equivalent illustration |
| Figure 5 | Insurance-data copula application | Application-specific reproduction script |

#### Figures 1 and 2

The Gaussian illustrative figures can be regenerated using:

```sh
Rscript scripts/reproduce_original_toy_figures_stage5c.R reproduced_results/gaussian_figures_run1
```

This script uses the original plotting code and random seed 5 to reconstruct the illustrative dataset of size 1,500 and the corresponding Beta-tree results.

The original manuscript-level numerical and pixel equivalence has not been independently established.

#### Figure 3

The saved localization figure is available in:

```text
figures/localized_alternatives/
```

The corresponding files are:

```text
figure3_example_localizations_final_B1000.pdf
figure3_example_localizations_final_B1000.png
```

The underlying simulation results and plotting utilities are located in:

```text
results/localized_alternatives/
simulations/localized_alternatives/
```

The repository provides the saved figure asset and associated simulation workflow. Exact regeneration of the original manuscript panel from its individual plotting inputs has not been independently established.

#### Figure 4

The original representative sample and plotting inputs for the overlapping Gaussian mixture illustration are unavailable.

A representative equivalent illustration comparing two- and three-component fits can be generated using:

```sh
Rscript scripts/reproduce_representative_mixture_figure_stage5c.R reproduced_results/mixture_figure_run1
```

This command uses a newly seeded overlapping-mixture dataset to illustrate the same methodological behavior.

It is not an exact reproduction of the original Figure 4 and does not repeat the mixture recovery study.

#### Figure 5

The insurance application command reproduces the GOF scores and corresponding localization plot:

```sh
Rscript scripts/reproduce_insurance_application_stage5c.R reproduced_results/insurance_run1
```

See the insurance application section below for details.

### Supplementary figures

| Figure | Description | Reproduction script |
|---|---|---|
| S1 | Global GOF power at significance level 0.05 | `scripts/reproduce_global_gof_figures.R` |
| S2 | Global GOF power at significance level 0.10 | `scripts/reproduce_global_gof_figures.R` |
| S3 | Power under contiguous alternatives | `scripts/reproduce_figures.R` |
| S4 | Global detection power under localized alternatives (Experiment B) | `scripts/reproduce_figures.R` |

To regenerate Figures S1 and S2:

```sh
Rscript scripts/reproduce_global_gof_figures.R reproduced_results/global_gof_figures_run1 final_B1000
```

This command uses the saved comparison summaries and produces PDF and PNG outputs for both significance levels.

To regenerate Figures S3 and S4:

```sh
Rscript scripts/reproduce_figures.R reproduced_results/supplementary_figures_run1
```

These figures are regenerated from the saved numerical results and recorded plotting workflows. Exact pixel-level equivalence to the original manuscript figures has not been established.

## Reproducing the illustrative examples and applications

### Gaussian goodness-of-fit example

The Gaussian example in Section 5.1 can be reproduced using:

```sh
Rscript scripts/reproduce_original_toy_example_stage5c.R reproduced_results/gaussian_example_run1
```

The command uses the original indexed random seeds and performs:

- 1,000 replicates under the null hypothesis.
- 1,000 replicates under the alternative.
- Sample size 1,500.
- Significance level 0.10.

The reproduced rejection rates are:

| Quantity | Reproduced estimate | Monte Carlo standard error |
|---|---:|---:|
| Type-I error | 0.069 | 0.008015 |
| Power | 0.937 | 0.007683 |

These correspond to the values 0.07 and 0.94 reported in the paper after rounding.

The command writes replicate-level results and numerical summaries to the specified output directory.

To reproduce only the illustrative figures, use the separate figure command described above.

The original experiment and plotting scripts are:

```text
toy_example.R
plotting_toy_example.R
```

These legacy scripts may execute simulation computations when sourced. The dedicated reproduction commands are recommended when reproducing specific outputs.

### Gaussian mixture model selection

The Gaussian mixture application in Section 6.1 is implemented in:

```text
mixture_example.R
```

The script contains the original experiment settings and model-fitting procedures.

For a small demonstration of Gaussian mixture model selection, use:

```sh
Rscript examples/05_mixture_selection.R
```

The reusable selection interface is documented in the [User Guide](USER_GUIDE.md).

The original representative plotting inputs for Figure 4 and a complete original replicate-level selection bundle are unavailable. The representative equivalent Figure 4 command provides an illustration of the method but does not reproduce the original recovery experiment.

The candidate-range sensitivity experiment in Supplementary Section 6 is a separate study, described below.

### Insurance-data copula application

The insurance application in Section 6.2 uses the `loss` dataset available through the R package `copula`.

Install the required dependencies as described in the [Computational Metadata](COMPUTATIONAL_METADATA.md) and [Examples and Applications Reproduction Notes](APPLICATION_REPRODUCTION.md).

Run:

```sh
Rscript scripts/reproduce_insurance_application_stage5c.R reproduced_results/insurance_application_run1
```

The script applies the original filtering and transformation procedure, including:

- Selection of uncensored observations.
- Transformation to pseudo-observations using ranks divided by the sample size plus one.
- Evaluation of the specified Clayton, Frank, and Gumbel–Hougaard copula models.

The reproduced GOF scores are:

| Copula | Reproduced GOF score | Reported score |
|---|---:|---:|
| Clayton | 0.9212598 | 0.92 |
| Frank | 0.9842520 | 0.98 |
| Gumbel–Hougaard | 1.0000000 | 1.00 |

The script generates the scores, localization information, computational metadata, and corresponding figure in PDF and PNG formats.

The original application script is:

```text
real_data_example.R
```

Further settings and dependencies for the Gaussian and insurance examples are documented in [Examples and Applications Reproduction Notes](APPLICATION_REPRODUCTION.md).

## Simulation studies

This section identifies the experiment scripts, configuration files, saved results, and supporting utilities for each numerical study.

The saved result sets named `final`, `final_B1000`, or similar correspond to the result sets used for the numerical analyses.

### 1. Global goodness-of-fit comparisons

**Paper:** Section 5.2 and Supplementary Section 1.

This study compares the Beta-tree procedure with projection-based Cramér–von Mises, kernel Stein discrepancy, and energy-distance tests.

The experiment considers Gaussian location and dependence departures, standardized Student distributions, and Gaussian mixture alternatives.

**Beta-tree simulation runner:**

```text
simulations/global_gof/run_simulations.R
```

**Competing-procedure runner:**

```text
simulations/gof_comparison/run_comparison.R
```

Experiment configurations are located in the corresponding simulation directories.

**Saved Beta-tree results:**

```text
results/global_gof/raw/final_B1000/
results/global_gof/summaries/final_B1000/
```

**Saved comparison results:**

```text
results/gof_comparison/raw/final_B1000/
results/gof_comparison/summaries/final_B1000/
```

**Saved null calibrations:**

```text
results/gof_comparison/calibration/final_M9999/
```

The Beta-tree study contains 102,000 method-result rows. The comparison study contains 408,000 rows across the four GOF procedures.

The comparison study incorporates the existing Beta-tree results and adds the competing procedures.

The projection and energy tests use saved null calibrations based on 9,999 simulations per sample size.

**Supporting utilities:**

```text
simulations/gof_comparison/summarize_comparison.R
simulations/gof_comparison/plot_comparison.R
simulations/gof_comparison/write_manuscript_summary.R
```

### 2. Contiguous alternatives

**Paper:** Section 5.2 and Supplementary Section 1.

This experiment investigates detection power under alternatives whose departure from the null decreases with increasing sample size.

**Runner and settings:**

```text
simulation_contiguous_alternatives/scripts/run_contiguous_simulation.R
simulation_contiguous_alternatives/scripts/contiguous_utils.R
```

**Saved results:**

```text
simulation_contiguous_alternatives/results/raw/final_B1000/
simulation_contiguous_alternatives/results/summaries/final_B1000/
```

**Supporting utilities:**

```text
simulation_contiguous_alternatives/scripts/summarize_contiguous.R
simulation_contiguous_alternatives/scripts/plot_contiguous.R
simulation_contiguous_alternatives/scripts/validate_contiguous_run.R
```

The null configuration reuses existing comparison-study null results. These observations should not be treated as an additional independent null simulation.

### 3. Localization under localized alternatives

**Paper:** Section 5.3 and Supplementary Section 2.

This study evaluates detection power and the spatial accuracy of the detected minimal significant rectangles.

Localization performance is measured using precision, recall, and intersection over union.

**Runner and configuration:**

```text
simulations/localized_alternatives/run_localized_simulations.R
simulations/localized_alternatives/config.R
```

**Saved results:**

```text
results/localized_alternatives/raw/final_B1000/
results/localized_alternatives/summaries/final_B1000/
```

**Supporting utilities:**

```text
simulations/localized_alternatives/summarize_localized_results.R
simulations/localized_alternatives/plot_localized_results.R
simulations/localized_alternatives/make_manuscript_summary.R
```

**Saved figures:**

```text
figures/localized_alternatives/
```

The principal experiment uses sample sizes 250, 500, and 1,000, seven departure configurations, and 1,000 replicates per configuration.

### 4. Sensitivity to region size

**Paper:** Section 5.3 and Supplementary Section 2.

This experiment investigates the effect of the spatial extent of the region of departure.

It uses the localized simulation runner and configuration described above.

**Saved results:**

```text
results/localized_alternatives/raw/region_size_B200/
results/localized_alternatives/summaries/region_size_B200/
```

**Plotting utility:**

```text
simulations/localized_alternatives/plot_sensitivity_results.R
```

This study uses 200 replicates per configuration.

### 5. Shrinking localized alternatives

**Paper:** Section 5.3 and Supplementary Section 2.

This experiment investigates detection and localization when the magnitude of the localized departure decreases with sample size.

It uses the same localized simulation framework.

**Saved results:**

```text
results/localized_alternatives/raw/local_sqrt_n_B1000/
results/localized_alternatives/summaries/local_sqrt_n_B1000/
```

**Plotting utility:**

```text
simulations/localized_alternatives/plot_sensitivity_results.R
```

The experiment uses 1,000 replicates per configuration.

### 6. Global detection power under localized alternatives (Experiment B)

**Paper:** Section 5.3 and Supplementary Section 2.

This experiment compares the global detection power of the Beta-tree procedure and the competing GOF tests under localized alternatives.

**Runner and settings:**

```text
simulation_localized_comparison/scripts/run_localized_comparison.R
simulation_localized_comparison/scripts/localized_comparison_utils.R
```

**Saved results:**

```text
simulation_localized_comparison/results/raw/final_B1000/
simulation_localized_comparison/results/summaries/final_B1000/
```

The study contains 7,000 simulated datasets and 28,000 method-result rows.

Validation, summarization, and plotting utilities are available in:

```text
simulation_localized_comparison/scripts/
```

The corresponding power figure can be regenerated from the saved summaries using `scripts/reproduce_figures.R`.

### 7. Dimension, orientation, and coordinate ordering

**Paper:** Section 5.4 and Supplementary Section 3.

This study investigates the effect of:

- Data dimension.
- Axis-aligned and oblique departures.
- Coordinate rotations.
- Coordinate ordering.
- Paired coordinate permutations.

**Runner and configuration:**

```text
simulations/dimension_orientation/run_dimension_orientation.R
simulations/dimension_orientation/config.R
```

**Saved replicate-level results:**

```text
results/dimension_orientation/raw/final_null_B1000/
results/dimension_orientation/raw/final_main_B1000/
results/dimension_orientation/raw/final_permutation_B1000/
results/dimension_orientation/raw/final_rotation_B1000/
```

**Combined results and summaries:**

```text
results/dimension_orientation/summaries/final_B1000/
```

The combined replicate-level result file is:

```text
combined_raw_final_B1000.rds
```

The saved study contains 103,000 result rows.

**Saved figures:**

```text
figures/dimension_orientation/final_B1000/
```

The experiment directory also contains summarization, validation, and plotting utilities.

The table reproduction utility calculates the corresponding summary statistics and paired decision-change proportions directly from the saved results.

### 8. Tree construction and full-tree versus leaf-only testing

**Paper:** Section 5.4 and Supplementary Section 4.

This study compares the use of all tree rectangles with the use of terminal rectangles only. It also examines sensitivity to the tree stopping threshold.

The performance measures include empirical type-I error, detection power, localization accuracy, runtime, and tree complexity.

**Runner and configuration:**

```text
simulations/tree_sensitivity/run_tree_sensitivity.R
simulations/tree_sensitivity/config.R
```

**Saved results:**

```text
results/tree_sensitivity/raw/final_B1000/
results/tree_sensitivity/summaries/final_B1000/
```

The study contains 69,000 result rows, corresponding to 69 configurations with 1,000 replicates each.

**Supporting utilities:**

```text
simulations/tree_sensitivity/summarize_tree_sensitivity.R
simulations/tree_sensitivity/make_figures.R
```

**Saved figures:**

```text
figures/tree_sensitivity/final_B1000/
```

The full-tree and leaf-only procedures are applied to the same simulated datasets and underlying tree constructions.

The corresponding multiplicity allocations are described in the paper and supplementary material.

### 9. Monte Carlo sample-size sensitivity

**Paper:** Section 5.5 and Supplementary Section 5.

This study investigates the effect of the Monte Carlo sample size on empirical type-I error, detection power, and runtime.

The procedure uses equal significance allocations to the Beta-tree and Clopper–Pearson interval families.

**Runner and settings:**

```text
simulation_mc_sensitivity_corrected_alpha/scripts/run_corrected_sensitivity.R
simulation_mc_sensitivity_corrected_alpha/scripts/corrected_alpha_utils.R
```

**Saved replicate-level results:**

```text
simulation_mc_sensitivity_corrected_alpha/results/replicate_results_full_B1000.csv
```

**Saved aggregated results:**

```text
simulation_mc_sensitivity_corrected_alpha/results/aggregated_results_full_B1000.csv
```

The numerical summaries can be regenerated using the table reproduction utilities.

Use the `simulation_mc_sensitivity_corrected_alpha/` directory when reproducing the results reported in the paper. Earlier Monte Carlo experiments, if available, use a different significance allocation and do not correspond to the reported results.

### 10. Gaussian mixture candidate-range sensitivity (Experiment A)

**Paper:** Supplementary Section 6.

This experiment investigates the sensitivity of Gaussian mixture component selection to the range of candidate component counts.

**Experiment scripts:**

```text
simulations/mixture_candidate_sensitivity/
```

**Saved results:**

```text
results/mixture_candidate_sensitivity/final_B1000/
```

The saved candidate-level GOF scores allow the component-selection results to be reconstructed for different candidate ranges without refitting every Gaussian mixture model.

The experiment uses a paired evaluation design. Its candidate-fitting and caching conventions preserve the recorded random number sequence used for the baseline comparisons.

These experiment-specific conventions should be distinguished from the general-purpose mixture-selection interface documented in the [User Guide](USER_GUIDE.md).

## Mapping to the supplementary material

The following table provides a section-level overview of the supplementary experiments.

| Supplementary section | Topic | Main experiment directory |
|---|---|---|
| Section 1 | Competing GOF procedures and contiguous alternatives | `simulations/gof_comparison/`, `simulation_contiguous_alternatives/` |
| Section 2 | Additional localization results and Experiment B | `simulations/localized_alternatives/`, `simulation_localized_comparison/` |
| Section 3 | Dimension, orientation, and coordinate ordering | `simulations/dimension_orientation/` |
| Section 4 | Tree construction and full-tree versus leaf-only testing | `simulations/tree_sensitivity/` |
| Section 5 | Monte Carlo sample-size sensitivity | `simulation_mc_sensitivity_corrected_alpha/` |
| Section 6 | Gaussian mixture candidate-range sensitivity (Experiment A) | `simulations/mixture_candidate_sensitivity/` |

The corresponding table numbers and saved-result directories are listed in the [Reproducing tables](#reproducing-tables) section.

## Important notes on saved results

### Authoritative result sets

The result directories identified throughout this guide contain the saved numerical inputs used to reconstruct the reported summaries.

Use the specified result sets rather than pilot runs, intermediate checkpoints, or earlier experiment configurations.

Where both CSV and RDS representations are provided, they offer alternative formats for accessing the numerical results. The experiment utilities determine which format is required for a particular calculation.

### Distinct null simulation studies

The file `null_type1_results_final.csv` originates from a separate null simulation study with its own random seed scheme.

Its results should not be pooled with null results from the global comparison, localized, dimension, tree-sensitivity, or Monte Carlo studies without accounting for their different experimental designs.

### Reused null results

The contiguous-alternative study reuses 12,000 null method-result rows from the global comparison study:

- Three sample sizes.
- Four GOF procedures.
- 1,000 replicates.

These rows are not additional independent null simulations.

### Cached mixture candidate scores

The candidate-range sensitivity study reconstructs component-selection decisions using saved candidate scores.

This allows comparisons across candidate ranges without repeating the original model fitting.

Reconstruction from saved candidate scores should be distinguished from independent refitting of all candidate models.

### Conditional localization measures

Some localization measures are reported conditional on rejection.

Consequently, when comparing two testing procedures, their localization summaries may be calculated over different subsets of simulation replicates.

Localization measures should therefore be interpreted together with the corresponding rejection probabilities and the definitions in the paper.

### Generated reproduction outputs

The reproduction commands generate new outputs in directories such as:

```text
reproduced_results/
validation/
```

These generated directories do not need to be present in a fresh copy of the repository.

The saved scientific inputs, experiment scripts, and reproduction utilities are provided separately.

Use a new output directory for each reproduction run and retain the original saved results unchanged.

## Computational environment

The experiments were implemented in R.

The software dependencies vary by experiment and include packages such as:

- `mvtnorm` for multivariate Gaussian probabilities.
- `steinsampling` for kernel Stein discrepancy tests.
- `copula` for copula models and the insurance dataset.
- `gsl` and `MASS` for experiment-specific calculations.

The historical kernel Stein discrepancy comparisons used `steinsampling` version 0.1.2. Readers seeking to reproduce that historical computational environment should consult the archived package version.

The [Computational Metadata](COMPUTATIONAL_METADATA.md) provides available information on:

- R and package versions.
- Random seeds.
- Simulation replication counts.
- Calibration and bootstrap settings.
- Parallelization.
- Runtime.
- Hardware and operating system.

The experiment-level configurations and metadata should be consulted before repeating the complete simulation studies.

Some historical environment information is incomplete. In particular, the repository does not provide a complete historical package lockfile covering every original experiment.

The core examples and tests are inexpensive, but the complete simulation experiments can require substantially more computation.

For example, the Gaussian mixture candidate-range sensitivity experiment required approximately 22.53 hours in its recorded computing environment.

## Scope and limitations of reproducibility

The repository supports several forms of reproducibility, which should be distinguished:

- **Reproduction from saved numerical results:** reconstruction of reported summaries, tables, and supported figures using the saved experiment outputs.
- **Regeneration using original code and seeds:** regeneration of illustrative examples for which the original code and random seeds are available.
- **Application reproduction:** repeated analysis of the original application dataset using the documented settings.
- **Representative equivalent illustrations:** regeneration of illustrative examples whose original plotting inputs are unavailable.
- **Simulation regeneration:** repetition of the numerical experiments using their documented configurations.

The numerical table exports and saved-result validation utilities do not independently repeat the complete simulation study.

Historical differences in package versions, numerical integration routines, random number generation, hardware, and parallel execution may affect exact numerical reproducibility when simulations are rerun.

The original plotting inputs for Figure 4 are unavailable, and the corresponding reproduction script therefore generates a representative equivalent illustration.

Main Figures 1 and 2 can be regenerated using the original plotting code and seed, while Figure 3 is available as a saved figure asset with its associated simulation workflow.

Exact pixel-level correspondence between regenerated figures and the original manuscript artwork has not been established.

## Further resources

- [Repository README](../README.md): overview and quick-start instructions.
- [User Guide](USER_GUIDE.md): detailed documentation of the reusable functions.
- [Computational Metadata](COMPUTATIONAL_METADATA.md): computational settings and dependencies.
- [Experiment Manifest](experiment_manifest.csv): structured overview of experiment configurations and result sources.
- [Examples and Applications Reproduction Notes](APPLICATION_REPRODUCTION.md): additional details for the Gaussian and insurance examples.
- [Paper](https://arxiv.org/abs/2606.29021): methodological development and numerical results.

## Citation

If you use the methodology, implementation, or reproducibility materials in your research, please cite:

Ho, V. N. P. and Walther, G. (2026). *Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model*. [arXiv:2606.29021](https://arxiv.org/abs/2606.29021).
