# Reproduction of Illustrative Examples and Applications

This document provides detailed instructions for reproducing the Gaussian goodness-of-fit illustration, the Gaussian mixture illustration, and the insurance-data application presented in:

**[Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model](https://arxiv.org/abs/2606.29021)**  
Valérie N. P. Ho and Guenther Walther

For reproduction of the broader simulation studies and supplementary results, see the [Reproduction Guide](REPRODUCTION_INDEX.md).

All commands below should be executed from the repository root. Specify a new output directory for each reproduction run.

## 1. Software dependencies

The documented reproduction of the illustrative examples and applications used the following computational environment:

| Software | Version |
|---|---|
| R | 4.5.3 |
| `mvtnorm` | 1.5.0 |
| `copula` | 1.1-7 |
| `gsl` | 2.1-9 |
| `ggplot2` | 4.0.5 |

The computations were performed on a 64-bit Windows system.

Install the required packages using:

```r
install.packages(c("mvtnorm", "copula", "gsl", "ggplot2"))
```

The versions listed above describe the documented reproduction environment. The complete historical package environment of the original examples is unavailable.

The reproduction scripts use the standard R library paths by default. Users with a separate R package library may optionally specify its location through the `BETA_TREE_R_LIB` environment variable.

Further information on dependencies and computational settings is available in the [Computational Metadata](COMPUTATIONAL_METADATA.md).

## 2. Gaussian goodness-of-fit illustration

This example corresponds to Section 5.1 and Figures 1 and 2 of the paper.

### Simulation settings

The observations are generated from a bivariate Gaussian distribution with mean vector and covariance matrix given by:

```r
mu <- c(5, 5)

Sigma <- matrix(
  c(1, 0.5, 0.5, 1),
  nrow = 2
)
```

The simulation settings are:

| Parameter | Value |
|---|---|
| Sample size | 1,500 |
| Significance level | 0.10 |
| Null replicates | 1,000 |
| Alternative replicates | 1,000 |
| Replicate seeds | 1 through 1,000 |

For empirical type-I error estimation, the hypothesized distribution is the same as the data-generating distribution.

For power estimation, the data-generating distribution remains unchanged, while the hypothesized Gaussian distribution has mean vector:

```r
mu_null <- c(5, 5.15)
```

The covariance matrix remains unchanged.

### Reproducing the numerical results

Run:

```sh
Rscript scripts/reproduce_original_toy_example_stage5c.R reproduced_results/gaussian_example_run1
```

The script uses the original replicate-indexed random seeds, resetting the seed separately for each replicate.

The reproduced numerical results are:

| Quantity | Rejections | Estimate | Monte Carlo standard error |
|---|---:|---:|---:|
| Type-I error | 69/1,000 | 0.069 | 0.008014924 |
| Power | 937/1,000 | 0.937 | 0.007683163 |

These estimates correspond to the reported values of 0.07 and 0.94 after rounding.

The recorded runtime for the 2,000 replicates was approximately 267.56 seconds. Actual runtime depends on the computational environment.

The generated replicate-level output includes the simulation condition, replicate number, random seed, GOF score, rejection decision, and elapsed time.

### Reproducing Figures 1 and 2

The illustrative figures use a dataset of size 1,500 generated with random seed 5.

Run:

```sh
Rscript scripts/reproduce_original_toy_figures_stage5c.R reproduced_results/gaussian_figures_run1
```

This command uses the original plotting functions and random seed to reconstruct the illustrative dataset, its Beta-tree partition, and the significant regions under the shifted null distribution.

The plotting command does not repeat the 2,000-replicate simulation experiment.

The figures are regenerated using the original code and seed. Exact numerical and pixel-level equivalence to the original manuscript panels has not been independently established.

### Original source files

The original experiment and plotting code are available in:

- [`toy_example.R`](../toy_example.R)
- [`plotting_toy_example.R`](../plotting_toy_example.R)

These scripts may execute simulation computations when sourced. The dedicated reproduction commands above are recommended when generating specific numerical or graphical outputs.

## 3. Gaussian mixture model illustration

This example corresponds to Section 6.1 and Figure 4 of the paper.

The original Gaussian mixture experiment is implemented in:

[`mixture_example.R`](../mixture_example.R)

The script contains the original mixture parameters, simulation settings, and model-fitting procedures.

### Reproducing the overlapping-mixture illustration

Figure 4 illustrates the assessment of two- and three-component Gaussian mixture fits using the Beta-tree GOF procedure.

The original representative dataset, random seed, fitted parameters, and plot-generation command are unavailable.

A dedicated reproduction script therefore generates a representative equivalent illustration using the original mixture distribution parameters and documented model-fitting procedure, with:

| Parameter | Value |
|---|---|
| Sample size | 10,000 |
| Random seed | 1 |
| Candidate component counts | 2 and 3 |
| Model fitting | Hartigan–Wong k-means |
| Number of random initializations | 25 |

Run:

```sh
Rscript scripts/reproduce_representative_mixture_figure_stage5c.R reproduced_results/mixture_figure_run1
```

The generated panels illustrate the same methodological setting using a newly generated representative dataset.

They are not exact reproductions of the original Figure 4.

This command generates only the illustrative fits and does not repeat the original mixture recovery experiment or the candidate-range sensitivity study.

### Applying Gaussian mixture selection to new data

For a small standalone example of the reusable mixture-selection procedure, run:

```sh
Rscript examples/05_mixture_selection.R
```

See the [User Guide](USER_GUIDE.md) for the function interface, candidate-selection criterion, covariance requirements, and interpretation of the resulting GOF scores.

## 4. Insurance-data copula application

This application corresponds to Section 6.2, Table 4, and Figure 5 of the paper.

### Dataset and preprocessing

The insurance dataset is available as `loss` in the R package `copula`.

It contains 1,500 observations before filtering.

The analysis retains observations satisfying:

```r
censored == 0
```

This leaves 1,466 uncensored observations.

Each variable is transformed into pseudo-observations using average ranks divided by the sample size plus one.

For a vector `x` of length `n`, the transformation is:

```r
rank(x, ties.method = "average") / (length(x) + 1)
```

### Candidate copula models

The application assesses three copula models using the parameters specified in the original analysis:

| Copula | Parameter |
|---|---:|
| Clayton | 0.939 |
| Frank | 3.143 |
| Gumbel–Hougaard | `1 / (1 - 0.319)` |

The significance level used for the GOF assessment is 0.10.

Rectangle probabilities are calculated through inclusion-exclusion using the corresponding copula distribution functions.

These probability calculations are deterministic. No random seed is specified in the original application script, and randomized numerical integration is not required for the reproduced analysis.

### Reproducing Table 4 and Figure 5

Run:

```sh
Rscript scripts/reproduce_insurance_application_stage5c.R reproduced_results/insurance_application_run1
```

The reproduced GOF scores are:

| Copula | Reproduced GOF score | Reported GOF score |
|---|---:|---:|
| Clayton | 0.9212598 | 0.92 |
| Frank | 0.9842520 | 0.98 |
| Gumbel–Hougaard | 1.0000000 | 1.00 |

The Gumbel–Hougaard copula is the only candidate achieving a GOF score of one.

The generated outputs include:

- GOF scores for the three copula models.
- Minimal significant rectangles.
- The Clayton copula localization figure in PDF and PNG formats.
- Computational metadata and session information.

The original application code is available in:

[`real_data_example.R`](../real_data_example.R)

The dedicated reproduction script evaluates the functions required for the application without executing unrelated examples contained in the original source file.

### Statistical interpretation

The copula application illustrates empirical model assessment and localization of departures from candidate distributions.

Because the candidate models are fitted distributions, the finite-sample type-I error guarantee established for fixed, fully specified null distributions does not automatically apply.

The GOF scores should therefore be interpreted as diagnostic measures of compatibility rather than as formal evidence that a fitted distribution is correct.

## 5. Scope and limitations of reproducibility

The reproduction commands in this document support:

- Regeneration of the Gaussian simulation example using its original replicate-indexed seeds.
- Regeneration of Figures 1 and 2 using the original plotting code and random seed.
- Reproduction of the insurance application scores and Clayton localization plot.
- Generation of a representative equivalent illustration for Figure 4.

The numerical results of the Gaussian and insurance examples agree with the reported manuscript values after rounding.

The original representative plotting inputs for Figure 4 are unavailable, so its reproduction command generates a new illustrative dataset rather than reconstructing the original figure.

Exact pixel-level correspondence between regenerated figures and the original manuscript artwork has not been established.

The complete historical software environment of the original examples is also unavailable. Differences in package versions, numerical routines, and random number generation may affect numerical reproducibility in other computational environments.

The commands provided here do not independently repeat the complete simulation study, the original Gaussian mixture recovery experiment, or the Gaussian mixture candidate-range sensitivity experiment.

## Further resources

- [Repository README](../README.md): overview and quick-start instructions.
- [User Guide](USER_GUIDE.md): detailed documentation of the reusable implementation.
- [Reproduction Guide](REPRODUCTION_INDEX.md): reproduction instructions for the simulation studies and supplementary results.
- [Computational Metadata](COMPUTATIONAL_METADATA.md): computational settings, dependencies, and runtime information.
- [Paper](https://arxiv.org/abs/2606.29021): methodological development and applications.

## License and attribution

See [LICENSE](../LICENSE) and [NOTICE](../NOTICE) for software licensing and attribution information. Third-party packages and datasets remain subject to their respective terms.
