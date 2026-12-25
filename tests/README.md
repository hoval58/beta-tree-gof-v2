# Beta-tree tests

## Run

From the repository root:

```text
Rscript tests/run_tests.R
```

The runner uses base R assertions because `testthat` was not installed in the
Stage 3 environment. It adds the existing `.r-library` to `.libPaths()` when
that directory exists; it does not install or modify packages. `mvtnorm` is
needed for Gaussian-mixture probability and mixture-selection checks. If it is
not available, those checks are reported as skipped. Other tests continue.

Each registered test is printed as PASS, FAIL, or SKIP. The runner reports a
summary and exits nonzero when any required test fails. It writes no files and
does not use existing results directories.

## Coverage

* `test_tree.R`: median splitting, coordinate cycling, child boundaries,
  stopping rule, node order/counts, unequal-depth branches, ties, root-only.
* `test_probabilities.R`: uniform and independent Normal probabilities,
  unbounded limits, support clipping, callback contract, Gaussian mixtures.
* `test_intervals_gof.R`: direct Beta quantiles, root convention, weighted and
  ordinary Bonferroni allocation, leaf-only allocation, score and rejection.
* `test_localization.R`: minimal rectangles (with duplicate geometry removed
  while preserving first occurrence), empty sets, clipping,
  area union, precision, recall, and IoU.
* `test_monte_carlo.R`: family budgets, deterministic counts, CP endpoints,
  root intervals, corrected-reference comparison, seed control, overlap rule.
* `test_mixture.R`: deterministic selection/ties, candidate validation,
  covariance validation, fitting defaults, selected-fit association, increasing
  candidate order including k=1, early stopping, and the 3D RNG sequence for
  candidate sets that start at k=2.
* `test_inputs_regression.R`: validation and fixed-data comparisons with the
  current local `beta_tree_functions.R` implementation.
* `test_examples.R`: the five lightweight examples, with plotting directed to
  a null graphics device.

## Tolerances and limitations

Exact tree and matrix comparisons use zero tolerance where the extracted code
should be identical. Direct Beta and CP quantile comparisons use tolerances
between 1e-12 and 1e-10. Multivariate Normal integration uses a looser 1e-8
tolerance. Score comparisons use 1e-15 where scores are fractions of a fixed
node count.

The suite checks implementation properties on small fixed examples; it is not
a proof of the theoretical finite-sample guarantee and does not reproduce the
full simulation study. RNG independence is a design assumption; the seed test
checks reproducible stream reset, not statistical independence. A direct
endpoint-only interval-overlap fixture is not exposed by the current public
API, so that test checks the production expression and its strict-separation
truth table. Candidate sets are validated before integer conversion, sorted,
and deduplicated. The public mixture selector evaluates in increasing order
and reports scores only for evaluated candidates; Experiment A retains its
separate RNG-preserving candidate evaluation design.

The Stage 3B run on R 4.5.3 passed all 72 tests, with 0 failures and 0 skips,
in approximately 1.5 seconds (excluding R startup locale warnings). The
runner exited with status 0. No universal runtime is claimed. In the node
table, the full-space root retains
the original NA boundary sentinel; probability callbacks receive -Inf/Inf.
