# Beta-tree GOF: User Guide

This guide describes how to apply the Beta-tree goodness-of-fit (GOF) procedure to multivariate data, specify a null distribution, interpret the results, localize departures, and perform Gaussian mixture model selection.

The methodology is described in:

**[Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model](https://arxiv.org/abs/2606.29021)**  
Valérie N. P. Ho and Guenther Walther

## Contents

- [Installation and setup](#installation-and-setup)
- [Goodness-of-fit testing with exact null probabilities](#goodness-of-fit-testing-with-exact-null-probabilities)
- [Tree construction and multiplicity correction](#tree-construction-and-multiplicity-correction)
- [Understanding the results](#understanding-the-results)
- [Localizing and visualizing departures](#localizing-and-visualizing-departures)
- [Goodness-of-fit testing with Monte Carlo null probabilities](#goodness-of-fit-testing-with-monte-carlo-null-probabilities)
- [Gaussian mixture model selection](#gaussian-mixture-model-selection)
- [Reproducibility and random number generation](#reproducibility-and-random-number-generation)
- [Statistical guarantees and limitations](#statistical-guarantees-and-limitations)
- [Further examples and resources](#further-examples-and-resources)

## Installation and setup

The implementation is written in R and can be used directly without installing a separate R package.

Clone or download the repository, set your working directory to the repository root, and load the implementation:

```r
source("R/load_beta_tree.R")
```

The core GOF procedure requires only base R when a user-supplied null probability function is available.

For multivariate Gaussian rectangle probabilities and Gaussian mixture model selection, install the `mvtnorm` package:

```r
install.packages("mvtnorm")
```

The loader does not install any dependencies automatically.

The implementation provides optional helpers for computing rectangle probabilities:

- `beta_tree_null_norm()` for multivariate Gaussian distributions.
- `beta_tree_mixture_probability()` for finite Gaussian mixture distributions.

Alternatively, users may supply their own probability functions for other null distributions.

## Goodness-of-fit testing with exact null probabilities

### Function interface

```r
fit <- beta_tree_gof_fit(
  X,
  null_probability,
  alpha = 0.05,
  method = "weighted_bonferroni"
)
```

### Arguments

| Argument | Description |
|---|---|
| `X` | Numeric matrix or data frame containing the observed data. Rows correspond to observations and columns to variables. |
| `null_probability` | Function computing the probability assigned to a rectangle by the specified null distribution. |
| `alpha` | Global significance level. Default: `0.05`. |
| `method` | Multiplicity correction. The default is `"weighted_bonferroni"`. |

The input `X` must contain finite numeric values, at least two observations, and at least one coordinate.

### Specifying the null distribution

The null distribution is specified through a probability callback of the form:

```r
null_probability <- function(lower, upper) {
  # Return the null probability of the rectangle
}
```

The arguments `lower` and `upper` are numeric vectors of length `d`, where `d` is the dimension of the data.

They describe the coordinate-wise boundaries of an axis-aligned rectangle.

The callback must:

- Accept arguments named `lower` and `upper`.
- Handle `-Inf` and `Inf` for unbounded rectangle boundaries.
- Return a single finite numeric probability between zero and one.
- Return one for the full-space rectangle corresponding to the root of the tree.

The callback is evaluated for the constructed rectangles. It may use analytical formulas, numerical integration, or appropriate distribution-specific probability functions.

### Example 1: Independent standard Gaussian distribution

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

The rectangle probability is the product of the marginal Gaussian probabilities because the coordinates are independent.

### Example 2: Uniform distribution on the unit square

Consider testing whether observations follow a uniform distribution on the unit square.

```r
set.seed(123)

X <- cbind(runif(250), runif(250))

uniform_rectangle <- function(lower, upper) {
  lower <- pmax(lower, 0)
  upper <- pmin(upper, 1)
  prod(pmax(upper - lower, 0))
}

fit <- beta_tree_gof_fit(
  X,
  null_probability = uniform_rectangle,
  alpha = 0.05
)

fit$score
fit$reject
```

The callback computes the area of the intersection between the requested rectangle and the support of the uniform distribution.

### Applying the procedure to your own data

To test a different distribution:

1. Supply your observations through `X`.
2. Define a callback computing rectangle probabilities under the hypothesized distribution.
3. Choose the significance level `alpha`.
4. Run `beta_tree_gof_fit()` and inspect the returned score, rejection decision, and significant rectangles.

If the rectangle probabilities cannot be computed directly, use the Monte Carlo interface described below.

## Tree construction and multiplicity correction

The Beta-tree recursively partitions the sample space into axis-aligned rectangles using coordinate-wise median splits.

The default construction follows the procedure described in the paper:

- Splitting starts with the first coordinate.
- Splitting coordinates cycle with tree depth.
- A node is made terminal when its observation count is strictly less than `4 * log(n)`, where `n` is the original sample size.
- The median observation used for a split is excluded from both child datasets.

The resulting tree contains rectangles at multiple spatial resolutions, allowing departures to be detected at different scales.

### Multiplicity correction

The default weighted Bonferroni correction allocates the global significance budget across tree depths and rectangles within each depth, following the allocation described in the paper.

The procedure constructs simultaneous Beta confidence intervals for the probability contents of the rectangles and compares them with the probabilities assigned by the null distribution.

A rectangle is significant when its null probability lies outside the corresponding confidence interval.

### Root convention

The root corresponds to the entire sample space. Its null probability and confidence interval are both exactly one, and its allocated significance level is zero.

The root is always compatible with the null distribution. It contributes to the denominator of the GOF score but never causes rejection.

The node table reports the smoothed empirical-mass quantity `(count + 1) / n`, including at the root. This quantity should not be confused with the root's probability content, which is exactly one.

### Split boundaries and ties

The two geometric child rectangles share the median split boundary.

Monte Carlo rectangle counting may include points on this shared boundary in both children. Under the continuous-distribution assumptions of the method, exact boundary ties occur with probability zero.

Applications involving discrete distributions, rounded observations, or substantial numbers of ties require additional care.

## Understanding the results

The exact-probability interface returns an object of class `beta_tree_gof_fit`.

### Main result fields

| Field | Description |
|---|---|
| `tree` | Constructed Beta-tree. |
| `node_table` | Detailed information for each rectangle in the tree. |
| `score` | Global GOF score. |
| `reject` | Logical indicator of global rejection. |
| `significant_rectangles` | All rectangles incompatible with the null distribution. |
| `minimal_significant_rectangles` | Minimal significant rectangles used for localization. |

### GOF score and rejection decision

The GOF score is the proportion of constructed rectangles whose null probabilities are compatible with their corresponding confidence intervals, including the root.

The score lies between zero and one.

- `fit$score == 1`: no rectangle is significant, and the null hypothesis is not rejected.
- `fit$score < 1`: at least one rectangle is significant, and the null hypothesis is rejected.

The rejection decision can be obtained directly:

```r
fit$reject
```

A score of one does not establish that the hypothesized distribution is correct. It indicates that the procedure has not detected a statistically significant departure at the specified significance level.

The GOF score is not a p-value or a probability that the null hypothesis is true.

### Rectangle-level information

The node table provides detailed information on the constructed rectangles:

```r
head(fit$node_table)
```

The information includes:

- Lower and upper rectangle coordinates.
- Observation count and empirical mass.
- Tree depth.
- Allocated significance level.
- Beta confidence interval.
- Null probability.
- Compatibility decision.

This information can be used to investigate individual regions and determine whether the hypothesized model assigns too much or too little probability to particular parts of the sample space.

## Localizing and visualizing departures

In addition to a global rejection decision, the Beta-tree identifies regions in which the observed data are incompatible with the hypothesized distribution.

### Significant rectangles

All significant rectangles can be obtained using:

```r
fit$significant_rectangles
```

Because the tree contains nested rectangles at different depths, significant rectangles may overlap or contain other significant rectangles.

### Minimal significant rectangles

For a more localized representation, use:

```r
fit$minimal_significant_rectangles
```

Minimal significant rectangles are obtained by removing significant rectangles that strictly contain another significant rectangle.

Duplicate geometries are also removed, preserving the first occurrence.

The returned rectangles are expressed in the original coordinate scale of the data. They are not automatically restricted to the unit square or another bounded region.

### Visualizing departures in two dimensions

The following example generates observations from a shifted Gaussian distribution and tests them against a standard Gaussian null.

```r
set.seed(123)

X <- cbind(
  rnorm(500, mean = 0.5),
  rnorm(500)
)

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

plot_beta_tree_rectangles(
  fit, X,
  xlim = range(X[, 1]),
  ylim = range(X[, 2])
)
```

The plot displays the observations together with the minimal significant rectangles.

The arguments `xlim` and `ylim` control the displayed region.

### Clipping rectangles to a finite window

Some rectangles may have unbounded boundaries. For visualization or area-based calculations, users may wish to restrict these rectangles to a finite region.

Use:

```r
beta_tree_clip_rectangles(rectangles, window = ...)
```

Clipping is explicit and should be performed relative to an appropriate support or analysis window.

For example, localization experiments involving distributions supported on the unit square can use that square as the clipping window.

### Localization metrics

For two-dimensional localization studies, the implementation provides the following utilities:

| Function | Description |
|---|---|
| `beta_tree_clip_rectangles()` | Restricts rectangles to a specified finite window. |
| `beta_tree_rectangle_union_area()` | Computes the union area of finite axis-aligned rectangles, accounting for overlaps. |
| `beta_tree_localization_metrics()` | Computes precision, recall, and intersection over union (IoU) relative to a known target rectangle. |

Let \(D\) denote the union of the detected regions and \(A\) denote the true region of departure in a simulation experiment. The localization metrics are defined as:

- **Precision:** the proportion of the detected area that belongs to the true region, \(|D \cap A| / |D|\).
- **Recall:** the proportion of the true region covered by the detected regions, \(|D \cap A| / |A|\).
- **Intersection over union (IoU):** \(|D \cap A| / |D \cup A|\).

These metrics are particularly useful in simulation studies where the true region of departure is known. The detected rectangles themselves can be used for diagnostic purposes when the true region is unknown.

## Goodness-of-fit testing with Monte Carlo null probabilities

For some distributions, rectangle probabilities may be difficult or computationally expensive to evaluate directly, even though simulation from the null distribution is straightforward.

The Monte Carlo interface addresses this situation by estimating rectangle probabilities from an independent sample generated under the null.

### Function interface

```r
fit_mc <- beta_tree_gof_mc_fit(
  X,
  sampler,
  m,
  alpha = 0.05,
  seed = NULL,
  method = "weighted_bonferroni"
)
```

### Arguments

| Argument | Description |
|---|---|
| `X` | Observed numeric data matrix or data frame. |
| `sampler` | Function generating independent observations from the specified null distribution. |
| `m` | Monte Carlo sample size. |
| `alpha` | Global significance level. |
| `seed` | Optional random seed for generating the Monte Carlo sample. |
| `method` | Multiplicity correction. Default: `"weighted_bonferroni"`. |

The sampler must accept a sample size and return a numeric matrix with the same number of columns as `X`.

The simulated observations must be independent draws from the fully specified null distribution and independent of the observed sample.

### Example

```r
set.seed(123)

X <- cbind(rnorm(250), rnorm(250))

normal_sampler <- function(n) {
  matrix(rnorm(2 * n), ncol = 2)
}

fit_mc <- beta_tree_gof_mc_fit(
  X,
  sampler = normal_sampler,
  m = 2000,
  alpha = 0.05,
  seed = 456
)

fit_mc$score
fit_mc$reject
fit_mc$minimal_significant_rectangles
```

### Accounting for Monte Carlo uncertainty

The Monte Carlo procedure constructs two families of confidence intervals:

1. Beta confidence intervals for the probability contents of the data-dependent rectangles.
2. Clopper–Pearson confidence intervals for their probabilities under the null distribution.

The global significance budget is divided equally between the two families, with `alpha / 2` allocated to each.

Within each family, the weighted depth allocation determines the significance level assigned to each rectangle.

A rectangle is significant when the two corresponding confidence intervals do not overlap.

For the root rectangle, the Monte Carlo count is `m`, and its probability estimate and confidence intervals are exactly one.

The Clopper–Pearson lower limit is zero when no simulated observations fall in a rectangle, and the upper limit is one when all simulated observations fall in it.

### Monte Carlo output

Additional information is available through:

```r
fit_mc$monte_carlo
```

This includes:

- Monte Carlo counts.
- Estimated null probabilities.
- Clopper–Pearson confidence limits.
- Confidence interval overlap indicators.
- Monte Carlo sample size.
- Significance budgets for the interval families and individual rectangles.

### Choosing the Monte Carlo sample size

The Monte Carlo sample size controls the precision with which the null probabilities are estimated.

A larger `m` generally produces narrower Clopper–Pearson intervals, reducing uncertainty in the null probabilities and potentially improving detection power.

The appropriate sample size depends on the dimension, observed sample size, probabilities of the constructed rectangles, and available computational resources.

The paper and supplementary material provide numerical investigations of the trade-off between Monte Carlo sample size, detection power, and computational cost.

## Gaussian mixture model selection

The Beta-tree GOF score can be used to assess fitted Gaussian mixture distributions and select the number of mixture components.

### Function interface

```r
selection <- beta_tree_mixture_select(
  X,
  candidates = 2:10,
  alpha = 0.10,
  true_components = NULL
)
```

### Arguments

| Argument | Description |
|---|---|
| `X` | Numeric data matrix or data frame. |
| `candidates` | Candidate numbers of Gaussian mixture components. Default: `2:10`. |
| `alpha` | Significance level used in the GOF assessment. Default: `0.10`. |
| `true_components` | Optional known component count, used to evaluate recovery in simulation studies. |

The candidate set must be a non-empty numeric vector of finite positive integers.

Duplicate candidate values are removed, and candidates are evaluated in increasing order.

### Selection procedure

For each candidate number of components, a Gaussian mixture model is fitted and assessed using the Beta-tree GOF score.

The procedure selects:

- The smallest candidate achieving a GOF score of one, if such a candidate exists.
- Otherwise, the smallest candidate attaining the maximum GOF score among the evaluated candidates.

Evaluation stops when a candidate achieves a score of one. Consequently, scores are available only for candidates that were actually evaluated.

### Gaussian mixture fitting

For candidates with more than one component, the procedure uses `stats::kmeans()` with:

- Hartigan–Wong clustering.
- 25 random initializations (`nstart = 25`).
- The default maximum of 10 iterations.

The Gaussian mixture parameters are obtained from the resulting clusters:

- Mixture weights are the cluster proportions.
- Component means are the cluster centers.
- Component covariance matrices are the within-cluster sample covariance matrices.

For a one-component candidate, the fitted distribution has weight one, with mean and covariance given by the sample mean and sample covariance matrix.

### Example

```r
set.seed(123)

X <- rbind(
  matrix(rnorm(1000, mean = -2), ncol = 2),
  matrix(rnorm(1000, mean =  2), ncol = 2)
)

selection <- beta_tree_mixture_select(
  X,
  candidates = 1:5,
  alpha = 0.10,
  true_components = 2
)

selection$selected_components
selection$candidate_scores
selection$achieved_score_one
```

Including candidate one allows the procedure to consider a single Gaussian distribution.

For real datasets where the number of components is unknown, omit `true_components` or leave it at its default value of `NULL`.

### Interpreting the results

| Field | Description |
|---|---|
| `selected_components` | Selected number of mixture components. |
| `selected_score` | GOF score of the selected candidate. |
| `achieved_score_one` | Whether an evaluated candidate achieved a score of one. |
| `maximum_score` | Maximum GOF score among evaluated candidates. |
| `candidate_scores` | GOF scores of candidates actually evaluated. |
| `evaluated_candidates` | Candidate component counts actually evaluated. |

When `true_components` is supplied, the result also provides information on whether the selected number of components matches the known component count.

Recovery of the true component count and attainment of a score of one are distinct outcomes.

### Covariance requirements

Each Gaussian component must have a valid covariance matrix.

Covariance matrices must be:

- Finite and symmetric.
- Positive semidefinite.
- Strictly positive along the diagonal.

Rank-deficient positive-semidefinite covariance matrices are allowed when supported by the probability calculation.

A component containing fewer than two observations or having an undefined covariance matrix produces an error identifying the relevant candidate and component.

No automatic covariance regularization is applied.

Users should therefore choose a candidate range appropriate for their sample size, dimension, and anticipated mixture structure.

### Statistical interpretation

Since the candidate mixture distributions are estimated from the same observations used for GOF assessment, the resulting scores should be interpreted as empirical model-selection criteria.

The finite-sample type-I error guarantee established for fixed, fully specified null distributions does not automatically extend to this setting.

## Reproducibility and random number generation

For reproducible analyses, set the R random seed before generating data or fitting models involving randomized procedures.

```r
set.seed(123)
```

The Monte Carlo interface additionally accepts a `seed` argument, which sets the R random seed immediately before generating the null sample.

Gaussian mixture fitting involves randomized k-means initialization. Numerical integration routines, including some multivariate Gaussian probability calculations performed by `mvtnorm::pmvnorm()`, may also consume random numbers.

Consequently, results may depend on:

- The initial random seed.
- The candidate set and evaluation order.
- Early stopping in mixture model selection.
- R and package versions.

For reproducible comparisons, keep these settings fixed.

Experiment-specific settings and historical computing environments are documented in the [Computational Metadata](COMPUTATIONAL_METADATA.md) and [Reproduction Guide](REPRODUCTION_INDEX.md).

## Statistical guarantees and limitations

### Fixed null distributions

The finite-sample type-I error guarantee applies to a fixed, fully specified continuous null distribution, subject to the assumptions in the paper.

The simultaneous confidence intervals account for multiplicity across the constructed rectangles, providing global error control at the specified significance level.

For the Monte Carlo procedure, the significance allocation additionally accounts for uncertainty in estimating null probabilities, provided the Monte Carlo sample is generated independently under the fixed null distribution.

### Fitted null distributions

When parameters of the null distribution are estimated from the same observations used to construct the Beta-tree, the fixed-null theoretical guarantee does not automatically apply.

Such applications should be interpreted as empirical model assessment, model selection, or diagnostic analysis.

Examples include:

- Selection of Gaussian mixture component counts.
- Assessment of fitted copula models.
- GOF assessment of other distributions fitted to the observed sample.

### Coordinate ordering and dimension

The Beta-tree uses axis-aligned partitions and cycles through the coordinates during construction.

Its detection power and localization performance may therefore depend on the orientation of a departure, the ordering of the variables, and the dimension of the data.

The theoretical fixed-null error guarantee and the empirical power of the procedure should be distinguished.

The paper and supplementary material investigate these effects through numerical experiments.

### Interpretation of localized regions

Significant rectangles identify regions whose probability contents are incompatible with the hypothesized distribution.

Minimal significant rectangles provide a more spatially focused representation of these departures.

They should not be interpreted as exact estimates of an unknown region of misspecification or as establishing that the model is correct everywhere outside the detected regions.

## Further examples and resources

The repository includes five standalone examples:

| Example | Description |
|---|---|
| [01_exact_gaussian.R](../examples/01_exact_gaussian.R) | Exact GOF testing under a Gaussian null. |
| [02_exact_uniform_square.R](../examples/02_exact_uniform_square.R) | Exact GOF testing under a uniform null. |
| [03_monte_carlo_null.R](../examples/03_monte_carlo_null.R) | GOF testing with simulated null probabilities. |
| [04_minimal_rectangles.R](../examples/04_minimal_rectangles.R) | Extraction and visualization of minimal significant rectangles. |
| [05_mixture_selection.R](../examples/05_mixture_selection.R) | Gaussian mixture model selection. |

Additional resources:

- [Repository README](../README.md): overview and quick-start instructions.
- [Reproduction Guide](REPRODUCTION_INDEX.md): instructions for reproducing the experiments and applications.
- [Computational Metadata](COMPUTATIONAL_METADATA.md): simulation settings, dependencies, and available runtime information.
- [Unit tests](../tests/): tests of the reusable implementation.

To run the unit tests from the repository root:

```sh
Rscript tests/run_tests.R
```

The complete test suite requires `mvtnorm`.

For the theoretical development and further numerical results, consult the [paper](https://arxiv.org/abs/2606.29021) and its supplementary material.

## License and attribution

The software source code is released under the GNU Affero General Public License, version 3 only (AGPL-3.0-only).

The implementation builds in part on the original [BetaTree implementation by Qian Zhao](https://github.com/zq00/BetaTree).

See [LICENSE](../LICENSE) and [NOTICE](../NOTICE) for licensing and attribution details.
