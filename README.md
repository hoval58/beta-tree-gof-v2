# Beta-trees for multivariate goodness-of-fit

This repository contains the R implementation and reproducibility materials accompanying the paper:

**[Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model](https://arxiv.org/abs/2606.29021)**  
Valérie N. P. Ho and Guenther Walther

## Overview

Beta-trees provide a multivariate goodness-of-fit (GOF) procedure that not only detects departures from a hypothesized distribution but also identifies regions of the sample space where these departures occur.

The method recursively partitions the sample space into axis-aligned rectangles and constructs simultaneous confidence intervals for their probability contents.

The implementation supports:

- Multivariate goodness-of-fit testing with finite-sample type-I error control.
- Localization and visualization of departures from a null distribution.
- Testing when null probabilities are available analytically or through Monte Carlo simulation.
- Selection of the number of components in Gaussian mixture models.
- Assessment of fitted copula models.

The finite-sample guarantees apply to fixed, fully specified continuous null distributions. Applications involving fitted distributions provide empirical model-selection and diagnostic tools.

## Getting started

### Installation

Clone or download this repository and open its root directory in R or RStudio.

The code targets R 4.0 or later and has been tested with R 4.5.3. The core GOF procedure requires only base R.

For Gaussian rectangle probabilities and Gaussian mixture model selection, install:

```r
install.packages("mvtnorm")
```

Load the Beta-tree functions:

```r
source("R/load_beta_tree.R")
```

No R package installation is required for the Beta-tree implementation itself.

## Usage

### 1. Goodness-of-fit testing

Suppose we want to test whether a bivariate dataset follows a standard Gaussian distribution with independent coordinates.

```r
set.seed(123)

X <- cbind(rnorm(250), rnorm(250))

normal_rectangle <- function(lower, upper) {
  prod(pnorm(upper) - pnorm(lower))
}

fit <- beta_tree_gof_fit(
  X,
  null_probability = normal_rectangle,
  alpha = 0.05
)

fit$score
fit$reject
```

The input `X` is an n-by-d numeric matrix or data frame, with observations in rows and variables in columns.

The argument `null_probability` is a function that computes the probability assigned by the null distribution to a rectangle specified by its lower and upper boundaries.

The GOF score takes values between 0 and 1:

- A score of 1 indicates that the null hypothesis is not rejected.
- A score below 1 indicates that at least one rectangle is significant and the null hypothesis is rejected.

To apply the procedure to your own data, replace `X` with your dataset and supply the corresponding null probability function.

### 2. Localizing departures from the null distribution

The fitted object provides the significant rectangles:

```r
fit$significant_rectangles
```

To obtain only the minimal significant rectangles:

```r
fit$minimal_significant_rectangles
```

These rectangles help identify where the hypothesized model is inconsistent with the observed data.

For two-dimensional datasets, the minimal significant rectangles can also be visualized:

```r
plot_beta_tree_rectangles(
  fit, X,
  xlim = range(X[, 1]),
  ylim = range(X[, 2])
)
```

For additional plotting and localization tools, see the [User Guide](docs/USER_GUIDE.md).

### 3. Testing with Monte Carlo null probabilities

When the null probability of a rectangle cannot be computed analytically, the procedure can instead use independent observations simulated from the null distribution.

```r
normal_sampler <- function(n) {
  matrix(rnorm(2 * n), ncol = 2)
}

fit_mc <- beta_tree_gof_mc_fit(
  X,
  sampler = normal_sampler,
  m = 2000,
  alpha = 0.05,
  seed = 123
)

fit_mc$score
fit_mc$reject
fit_mc$monte_carlo
```

Here, `m` is the Monte Carlo sample size. The sampler must generate independent observations from the specified null distribution, independently of the observed data.

The procedure accounts for Monte Carlo uncertainty through Clopper–Pearson confidence intervals, allocating half of the global significance level to each family of confidence intervals.

### 4. Gaussian mixture model selection

The Beta-tree GOF score can also be used to select the number of components in a Gaussian mixture model.

```r
set.seed(123)

X_mix <- rbind(
  matrix(rnorm(1000, mean = -2), ncol = 2),
  matrix(rnorm(1000, mean =  2), ncol = 2)
)

selection <- beta_tree_mixture_select(
  X_mix,
  candidates = 2:5,
  alpha = 0.10
)

selection$selected_components
selection$candidate_scores
selection$achieved_score_one
```

For each candidate number of components, a Gaussian mixture is fitted using k-means clustering and assessed using the Beta-tree GOF score.

The procedure selects the smallest candidate achieving a score of 1. If no candidate achieves 1, it selects the smallest candidate attaining the highest score.

Because the candidate distributions are fitted to the observed data, this application is interpreted as an empirical model-selection procedure rather than a test covered by the fixed-null finite-sample guarantee.

## Further examples and documentation

The [examples/](examples/) directory contains five standalone examples covering:

1. Goodness-of-fit testing under a Gaussian null.
2. Goodness-of-fit testing under a uniform null.
3. Testing with Monte Carlo null probabilities.
4. Extraction and visualization of minimal significant rectangles.
5. Gaussian mixture model selection.

The following documentation provides further details:

| Documentation | Description |
|---|---|
| [User Guide](docs/USER_GUIDE.md) | Function arguments, probability callbacks, returned objects, and practical usage |
| [Reproduction Guide](docs/REPRODUCTION_INDEX.md) | Instructions for reproducing the simulation studies and applications in the paper |
| [Computational Metadata](docs/COMPUTATIONAL_METADATA.md) | Package versions, simulation settings, and computational requirements |

## Reproducing the paper

The repository includes the simulation scripts, saved numerical results, calibration inputs, and figure assets associated with the paper.

Two reproduction workflows are available:

- **Reproduction from saved results:** regenerate numerical summaries, tables, and figures without repeating the simulation experiments.
- **Full simulation regeneration:** run the original experiment scripts using the documented settings and dependencies.

The first option is recommended for readers who wish to inspect and verify the reported results without incurring substantial computational costs.

### Running the tests

From the repository root:

```sh
Rscript tests/run_tests.R
```

Install `mvtnorm` before running the complete test suite.

The tests cover tree construction, probability calculations, confidence intervals, multiplicity correction, rejection decisions, localization, Monte Carlo allocation, and mixture model selection.

### Reproducing tables and figures from saved results

```sh
Rscript scripts/validate_saved_results.R
Rscript scripts/reproduce_tables.R reproduced_results/tables_run1
Rscript scripts/reproduce_figures.R reproduced_results/figures_run1
```

Additional reproduction scripts and manuscript-specific instructions are provided in the [Reproduction Guide](docs/REPRODUCTION_INDEX.md).

These commands use existing saved results and do not launch the full simulation studies.

### Simulation studies

The simulation materials cover:

- Comparisons with projection-based Cramér–von Mises, kernel Stein discrepancy, and energy-distance tests.
- Global and localized alternatives.
- Localization accuracy.
- Sensitivity to dimension, coordinate orientation and ordering.
- Full-tree versus leaf-only testing.
- Sensitivity to tree construction and stopping thresholds.
- Monte Carlo sample-size sensitivity.
- Gaussian mixture model selection.

### Applications

Reproduction scripts are also provided for the Gaussian illustrative example and the insurance-data copula application.

The Gaussian example figures can be regenerated using the original plotting code and random seed, although exact equivalence to the original manuscript panels has not been independently established.

For the overlapping Gaussian mixture illustration in Figure 4, a representative equivalent figure is provided because the original plotting inputs are unavailable.

See the [Illustrative Examples and Applications Reproduction Guide](docs/STAGE5C_REPRODUCTION.md) for detailed instructions and reproducibility limitations.

## Computational requirements

The core GOF procedure, standalone examples, and unit tests can be run on a standard personal computer.

The full simulation studies require additional R packages and considerably more computation. Depending on the experiment, these packages include `mvtnorm`, `steinsampling`, `copula`, `gsl`, and `MASS`.

Historical package versions, random seeds, calibration settings, and available runtime information are documented in the [Computational Metadata](docs/COMPUTATIONAL_METADATA.md).

Saved results are provided to facilitate reproduction without repeating computationally expensive experiments.

## Repository structure

| Directory | Contents |
|---|---|
| `R/` | Reusable Beta-tree GOF functions |
| `examples/` | Standalone usage examples |
| `tests/` | Unit and regression tests |
| `simulations/`, `simulation_*/` | Simulation scripts and experiment-specific utilities |
| `results/` | Saved numerical results and calibration inputs |
| `figures/` | Saved figures |
| `scripts/` | Validation and reproduction utilities |
| `docs/` | User documentation and reproduction instructions |

## Citation

If you use this methodology or implementation in your research, please cite:

Ho, V. N. P. and Walther, G. (2026). *Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model*. [arXiv:2606.29021](https://arxiv.org/abs/2606.29021).

## Acknowledgments

The implementation builds on the original [BetaTree implementation by Qian Zhao](https://github.com/zq00/BetaTree) and the Beta-tree methodology developed by Guenther Walther and Qian Zhao.

## License

The software source code is released under the GNU Affero General Public License, version 3 only (AGPL-3.0-only).

See [LICENSE](LICENSE) and [NOTICE](NOTICE) for licensing and attribution information.

Third-party dependencies retain their respective licenses. The software license does not automatically extend to the manuscript, saved numerical results, figures, or third-party data.
