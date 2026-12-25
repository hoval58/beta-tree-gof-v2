# Beta-tree GOF: preliminary user guide

## Status

This is a preliminary interface extracted from the current local
`beta_tree_functions.R` and the corrected Monte Carlo utilities. It is not yet
a formal package and has not undergone the full Stage 3 regression suite. The
original source and all experiment files remain in place.

## Load the implementation

From the repository root:

```r
source("R/load_beta_tree.R")
```

Base R is required. Gaussian mixture probability calculations also require the
already available `mvtnorm` package. No package is installed by the loader.
`beta_tree_null_norm()` and `beta_tree_mixture_probability()` are optional
helpers for multivariate Normal and finite Gaussian mixture rectangle
probabilities; a user may instead supply any valid callback.

## Exact-probability interface

```r
fit <- beta_tree_gof_fit(X, null_probability, alpha = 0.05,
                         method = "weighted_bonferroni")
```

`X` must be a finite numeric n-by-d matrix or data frame with at least two
observations and one coordinate. `null_probability` is called once per
constructed rectangle as `null_probability(lower=..., upper=...)`. Both
arguments are numeric vectors of length d. Unbounded root coordinates are
passed as `-Inf` and `Inf`. Return one finite numeric probability in [0,1].
The root callback must return one for the full-space rectangle.

The default minimum node size is the original strict stopping rule: a node is
made terminal when its observation count is less than `4*log(n)`. Splits start
on coordinate 1 and cycle by depth. The default multiplicity correction is
`weighted_bonferroni`, matching the local implementation.

The result has class `beta_tree_gof_fit` and contains `tree`, `node_table`,
`score`, `reject`, `significant_rectangles`, and
`minimal_significant_rectangles`. Node table columns include lower/upper
coordinates, empirical mass, Beta CI, count, depth, node alpha, null
probability, and compatibility decision. The score is the fraction of all
constructed rectangles compatible with the null, including the root. The
global rejection decision is true exactly when at least one rectangle is
incompatible (equivalently, score is less than one).

Example with a fully specified independent standard Gaussian null:

```r
X <- matrix(rnorm(200), ncol = 2)
normal_rectangle <- function(lower, upper) {
  prod(pnorm(upper) - pnorm(lower))
}
fit <- beta_tree_gof_fit(X, normal_rectangle, alpha = 0.05)
fit$score
fit$reject
fit$minimal_significant_rectangles
```

## Root, split, and rectangle conventions

The root has null content one, node alpha zero, and confidence interval
`[1,1]`, as specified in the revised manuscript. It always contributes one to
the score denominator and never causes rejection. The non-root Beta intervals
and tree traversal are retained from the existing implementation. The node
table keeps the original smoothed empirical-mass formula `(count+1)/n`, even
at the root; the root's null probability and interval are reported exactly as
one.

The construction excludes the median observation from both child data sets.
The two geometric child rectangles share the median split boundary. Some
Monte Carlo rectangle counting routes points with inclusive comparisons on
both sides. Exact ties can therefore be counted in both geometric children;
this convention is retained. The stated finite-sample guarantee concerns
continuous distributions under its assumptions.

`significant_rectangles` lists every incompatible rectangle. Minimal
significant rectangles remove any significant rectangle that strictly
contains another significant rectangle and remove duplicate geometries while
preserving the first occurrence. They are returned in the original coordinate
scale; arbitrary data are not clipped to the unit square.

For 2D results, call `beta_tree_clip_rectangles(rectangles, window=...)` when
you want to restrict regions to a specified finite plotting/support window.
`beta_tree_rectangle_union_area()` calculates the exact union area of finite
axis-aligned rectangles, and `beta_tree_localization_metrics()` reports
precision, recall, and IoU against a named target rectangle. Clipping is
explicit and occurs only when requested by these localization helpers.

For two-dimensional data, `plot_beta_tree_rectangles(fit, X)` plots the
observations and minimal significant rectangles. Specify `xlim` and `ylim` for
the desired view window.

## Monte Carlo interface

```r
fit <- beta_tree_gof_mc_fit(X, sampler, m, alpha = 0.05, seed = NULL,
                            method = "weighted_bonferroni")
```

`sampler(n)` must return an n-by-d numeric matrix of independent draws from
the fully specified null. Those draws must be independent of the observed
sample. Supplying `seed` sets the R RNG seed immediately before sampling.
The returned `fit$monte_carlo` contains counts, estimates, Clopper–Pearson
limits, overlap indicators, sample size, and family/node budgets.

The global alpha budget is split equally: alpha/2 for the Beta-tree interval
family and alpha/2 for the Clopper–Pearson family. Each family uses the
weighted depth allocation. The root Monte Carlo count must equal m; its
probability estimate and both root intervals are one. Clopper–Pearson limits
are explicitly set to zero/one at zero/all successes, respectively.

## Mixture selection

```r
selection <- beta_tree_mixture_select(X, candidates = 2:10,
                                      alpha = 0.10,
                                      true_components = NULL)
```

Candidate input must be a non-empty numeric vector of finite positive integers.
Duplicates are removed and valid candidates are evaluated in increasing order.
The procedure stops at the first GOF score of one. If none of the evaluated
candidates scores one, it selects the smallest candidate attaining the maximum
score. `candidate_scores` and `evaluated_candidates` contain only fits actually
run; no scores are fabricated after early stopping. `maximum_score` is the
maximum among evaluated candidates.

Fits use Hartigan-Wong `stats::kmeans` with `nstart=25` and the R default of ten
iterations. Weights are cluster proportions, means are cluster centers, and
covariances are within-cluster sample covariances. The one-component fit is
analytic: weight one, sample mean, and sample covariance. The result
distinguishes selected component count, selected score, whether score one was
achieved, maximum score, evaluated candidates, and optional recovery when
`true_components` is supplied.

Covariances must be finite, symmetric, have positive marginal variances, and
be positive semidefinite. Rank-deficient positive-semidefinite matrices with
positive diagonal entries are allowed because `mvtnorm` supports them. A
component with fewer than two observations or an undefined covariance raises
an error identifying the candidate and component. No covariance regularization
is applied.

Three-dimensional `mvtnorm::pmvnorm` integration can consume random numbers.
Candidate order and early stopping therefore matter. When candidate 1 is
included, it is evaluated first as specified by Algorithm 1. Its probability
calculation may consume random numbers and thereby change the later RNG state.
For candidate sets beginning at 2, the public wrapper preserves their existing
increasing order. The Experiment A candidate-range sensitivity implementation
is experiment-specific: it evaluates candidates 2 onward and computes candidate
1 separately to preserve its paired baseline RNG sequence. That implementation
and its saved results remain unchanged.

## Guarantees and limitations

The finite-sample type-I error guarantee applies to a fixed, fully specified
continuous null distribution satisfying the method's assumptions. When null
parameters are estimated from the same data, the result should be treated as
empirical model assessment and diagnostic information, as in the revised
manuscript; the fixed-null guarantee does not automatically apply.

The API is preliminary. It does not claim that the entire repository is fully
reproducible or fully validated. See the repository audit and experiment-level
documentation for existing outputs, seeds, and validation status. The root
README's attribution to the original BetaTree implementation remains in place;
no new license is assigned here.
