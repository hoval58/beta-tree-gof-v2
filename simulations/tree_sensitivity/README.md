# Beta-tree construction sensitivity

This isolated study compares the manuscript full tree with a leaf-only test and
minimum-node-size thresholds `c * log(n)` for `c` in `{2, 4, 8}`. It does not
modify the splitting rule or add competitor methods. The original pruning rule
is not included because the repository contains no pruning implementation.

The root is retained when reporting total tree size, matching the existing
repository convention, but is never tested. `number_of_tested_nodes` records
the simultaneous testing collection explicitly.

For a tree of maximum depth `D`, the full-tree depth weight at depth `h` is
proportional to `1 / (D - h + 2)`, for `h = 1, ..., D`, and is divided equally
among nodes at that depth. This exactly matches the existing weighted
Bonferroni implementation. For leaves only, the same weights are normalized
over depths containing leaves and divided equally among the leaves at each
depth. In both variants, the local levels sum to `alpha` (up to floating-point
roundoff).

Split coordinate at an internal node of depth `h` is `(h %% d) + 1`. Thus a
maximum node depth of `D` corresponds to splits at internal depths `0, ..., D-1`,
not automatically to a split at depth `D`.

