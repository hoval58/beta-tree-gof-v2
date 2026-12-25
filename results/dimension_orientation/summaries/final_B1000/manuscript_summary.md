# Beta-tree dimension, orientation, and coordinate-order sensitivity

## Design

We tested the unchanged weighted-Bonferroni Beta-tree procedure under the fully specified null N_d(0,I_d), with n=1000, alpha=0.05, d in {2,5,10,20}, and B=1000. Rectangle probabilities were computed exactly as products of univariate standard-normal probabilities. Axis and diagonal alternatives had the same Euclidean mean-shift norm. No mean or covariance parameters were estimated.

## Empirical size

Empirical type-I error was 0.044 (d=2), 0.032 (d=5), 0.048 (d=10), 0.044 (d=20). The corresponding MCSEs ranged from 0.0056 to 0.0068. Thus size showed no monotone deterioration with dimension; the d=5 estimate was somewhat conservative, while the other estimates were close to 0.05 at this Monte Carlo resolution.

## Dimension and orientation

Power for the axis-aligned shift was comparatively stable across dimension. At shift norm 0.10 it was 0.433, 0.372, 0.388, 0.369 for d=2,5,10,20; at norm 0.20 the corresponding values were 0.988, 0.982, 0.978, 0.985.
In contrast, diagonal-shift power fell sharply with dimension despite identical Euclidean shift norm. At norm 0.10 it declined from 0.344 at d=2 to 0.069 at d=20; at norm 0.20 it declined from 0.970 to 0.129. The equal-norm axis/diagonal gap therefore grew with dimension.

## Coordinate ordering

The position of the informative coordinate materially affected power. For d=10 and shift norm 0.20, power was 0.985 for the first coordinate, 0.160 for the middle coordinate, and 0.040 for the last coordinate. For d=20, the corresponding values were 0.981, 0.045, and 0.045.
With n=1000, every fitted tree had 127 nodes and maximum depth 6 under the existing stopping rule. Consequently, coordinates after position 6 were never split on. This explains why d=20 middle (position 10) and last (position 20) results were identical within paired replicates and remained near null rejection rates even for large shifts.

## Explicit paired permutation study

At d=10, moving the same informative variable through positions 1,...,10 reduced power from 0.361 to 0.036 at shift norm 0.10, and from 0.976 to 0.045 at norm 0.20.
The reject/non-reject decision changed across permutations for 0.419 of datasets at norm 0.10 and 0.957 at norm 0.20. These are paired quantities: each dataset was evaluated at every coordinate position and was not treated as ten independent datasets.

## Optional two-dimensional rotation check

At shift norm 0.20, rejection rates at angles 0, pi/8, and pi/4 were 0.989, 0.989, 0.971, respectively. This small check shows a modest orientation difference in d=2, much smaller than the high-dimensional axis/diagonal gaps.

## Runtime and tree complexity

Under the null, median end-to-end runtime increased from 10.98 ms at d=2 to 16.05 ms at d=20. For the representative axis shift of norm 0.20, it increased from 16.96 ms to 27.49 ms.
Node count (127) and maximum depth (6) did not change with dimension because they are determined by n and the unchanged minimum-node-size stopping rule in this design. Runtime nevertheless increased modestly because sorting and exact rectangle-probability calculations operate on higher-dimensional rows.

## Interpretation

Because the current Beta-tree construction uses axis-aligned rectangles and deterministic cycling through coordinates, it is not invariant to rotations or permutations of the variables. This sensitivity study shows that the resulting effect on power can be substantial, especially when signal is spread over many coordinates or occurs after the coordinates reached by the finite-depth tree. This is a limitation of the current construction. The empirical-size results do not suggest that the power patterns are caused by severe dimension-dependent size distortion.

The non-monotone differences among a few adjacent dimension/effect settings are small relative to the main patterns and are compatible with Monte Carlo variation and the discrete nodewise rejection rule. No claim of rotation or permutation invariance is made.
