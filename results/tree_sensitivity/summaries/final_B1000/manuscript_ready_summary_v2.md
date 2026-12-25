# Tree-construction sensitivity: manuscript-ready summary

The study used B=1000 paired datasets per configuration, n in {500,1000}, alpha=0.05, full-tree and leaf-only testing, and stopping thresholds c log(n) for c in {2,4,8}. No pruned-tree comparison was included because the repository contains no implementation of the original pruning procedure.

## Main findings

### 1. Does retaining internal nodes improve global detection power?

At the default 4 log(n) threshold, full-minus-leaf global-power differences ranged from -0.055 to 0.133. Across the four n/effect combinations the signs were 2 positive, 1 negative, and 1 zero. Thus the answer is configuration-dependent: internal nodes help when the departure is visible at a coarser scale, but their additional multiplicity can reduce power when leaf-scale evidence dominates.

| n | a | power(full)-power(leaves) |
| --- | --- | --- |
| 1000.000 | 0.700 | 0.049 |
| 1000.000 | 0.850 | 0.133 |
| 500.000 | 0.700 | 0.000 |
| 500.000 | 0.850 | -0.055 |

### 2. Does retaining internal nodes improve localized detection?

At 4 log(n), localized detection differences ranged from 0.007 to 0.124; their signs were 4 positive, 0 negative, and 0 zero.

### 3. Does retaining internal nodes improve localization accuracy?

Conditional-on-rejection IoU differences ranged from -0.113 to 0.035, recall differences from 0.074 to 0.458, and precision differences from -0.465 to -0.126. Internal nodes generally enlarge the reported union and favor recall, whereas leaf-only flags are finer and can favor precision. Conditional localization comparisons should be interpreted together with detection probability because the conditioning sets differ between procedures.

| n | epsilon | detection diff | precision diff | recall diff | IoU diff |
| --- | --- | --- | --- | --- | --- |
| 1000.000 | 0.040 | 0.009 | -0.374 | 0.254 | -0.007 |
| 1000.000 | 0.080 | 0.007 | -0.465 | 0.074 | -0.113 |
| 500.000 | 0.040 | 0.064 | -0.126 | 0.458 | 0.035 |
| 500.000 | 0.080 | 0.124 | -0.298 | 0.259 | -0.051 |

### 4. What is the multiplicity cost of the full tree?

A full binary tree with L leaves tests 2L-2 non-root nodes, whereas leaf-only testing uses L rectangles. Full-tree local levels are therefore spread over nearly twice as many tests and across multiple depths. The empirical contrasts above show that this cost is sometimes offset by useful coarse-scale rectangles and sometimes is not.

### 5. How sensitive are size and power to the 4 log(n) threshold?

Empirical size across all n/variant/threshold combinations ranged from 0.020 to 0.059. At n=500, full-tree size was 0.042--0.044 and leaf-only size was 0.049--0.059. At n=1000, full-tree size was 0.020--0.023 while leaf-only size was 0.038--0.042. Thus the full procedure is materially more conservative at n=1000; power comparisons between the two node collections should not be attributed solely to multiplicity. Global power across the full grid ranged from 0.068 to 0.989, and localized detection ranged from 0.090 to 0.986. Threshold effects are not uniformly monotone, so 4 log(n) is a resolution/multiplicity compromise rather than an empirically optimized constant.

### 6. How does the threshold affect depth and number of nodes?

For n=500, changing c from 8 to 4 to 2 gives 31, 63, and 127 total nodes and maximum depths 4, 5, and 6. For n=1000 it gives 63, 127, and 255 nodes and depths 5, 6, and 7. Each halving of c approximately doubles the tree size and adds one split level.

### 7. Does lowering the threshold help signals in later coordinates?

| signal coordinate | c | power | MCSE |
| --- | --- | --- | --- |
| 1.000 | 2.000 | 0.981 | 0.004 |
| 1.000 | 4.000 | 0.982 | 0.004 |
| 1.000 | 8.000 | 0.983 | 0.004 |
| 5.000 | 2.000 | 0.144 | 0.011 |
| 5.000 | 4.000 | 0.157 | 0.012 |
| 5.000 | 8.000 | 0.162 | 0.012 |
| 10.000 | 2.000 | 0.037 | 0.006 |
| 10.000 | 4.000 | 0.038 | 0.006 |
| 10.000 | 8.000 | 0.043 | 0.006 |

The actual split-coordinate sets are 1:7 for c=2, 1:6 for c=4, and 1:5 for c=8. Lowering the threshold therefore reaches coordinates 6 and 7, but still never reaches coordinate 10. Consequently the coordinate-10 experiment is a negative structural control: no requested threshold can directly adapt a split to that signal. Coordinate 5 is reached under all three thresholds.

### 8. What runtime cost is incurred by deeper trees?

For full-tree null fits, the c=2/c=8 mean-runtime ratio was 3.761 and 3.693 for n=500 and n=1000, respectively. Runtime grows with the number of tested rectangles, although absolute per-fit times remain small in this grid.

### 9. Is 4 log(n) empirically defensible as a default?

Yes as a pragmatic compromise, but not as a demonstrated optimum. It retains one more level than 8 log(n), uses about half as many nodes as 2 log(n), and did not show a universal power or localization disadvantage. Its full-tree empirical size at n=1000 was conservative (0.020), so the evidence supports defensibility rather than optimality. The non-monotone power patterns rule out claiming that any constant is uniformly best.

### 10. Limitations and non-monotone patterns

The global alternatives deliberately span a weak/moderate and a strong regime; a=0.85 is close to saturation at n=1000. Likewise, delta=0.20 nearly saturates coordinate-1 power, limiting sensitivity to a small multiplicity loss there. Coordinate 10 remains unreachable even at 2 log(n). Localization metrics are conditional on rejection and therefore compare different selected replicate sets. Finally, the study evaluates only the repository's unpruned full tree and a theoretically recalibrated leaf-only variant; it does not evaluate the original published pruning algorithm.

## d=10 tree structure

| c | nodes | leaves | maximum depth | split coordinates | median seconds |
| --- | --- | --- | --- | --- | --- |
| 2.000 | 255.000 | 128.000 | 7.000 | 1,2,3,4,5,6,7 | 0.120 |
| 4.000 | 127.000 | 64.000 | 6.000 | 1,2,3,4,5,6 | 0.057 |
| 8.000 | 63.000 | 32.000 | 5.000 | 1,2,3,4,5 | 0.030 |

## Size and complexity table

| n | tree_variant | threshold | empirical_size | MCSE | mean_nodes | mean_leaves | maximum_depth | median_runtime_seconds |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 500.000 | full | 2.000 | 0.044 | 0.006 | 127.000 | 64.000 | 6.000 | 0.010 |
| 500.000 | leaves_only | 2.000 | 0.049 | 0.007 | 127.000 | 64.000 | 6.000 | 0.000 |
| 500.000 | full | 4.000 | 0.044 | 0.006 | 63.000 | 32.000 | 5.000 | 0.000 |
| 500.000 | leaves_only | 4.000 | 0.049 | 0.007 | 63.000 | 32.000 | 5.000 | 0.000 |
| 500.000 | full | 8.000 | 0.042 | 0.006 | 31.000 | 16.000 | 4.000 | 0.000 |
| 500.000 | leaves_only | 8.000 | 0.059 | 0.007 | 31.000 | 16.000 | 4.000 | 0.000 |
| 1000.000 | full | 2.000 | 0.023 | 0.005 | 255.000 | 128.000 | 7.000 | 0.030 |
| 1000.000 | leaves_only | 2.000 | 0.042 | 0.006 | 255.000 | 128.000 | 7.000 | 0.020 |
| 1000.000 | full | 4.000 | 0.020 | 0.004 | 127.000 | 64.000 | 6.000 | 0.010 |
| 1000.000 | leaves_only | 4.000 | 0.042 | 0.006 | 127.000 | 64.000 | 6.000 | 0.010 |
| 1000.000 | full | 8.000 | 0.021 | 0.005 | 63.000 | 32.000 | 5.000 | 0.000 |
| 1000.000 | leaves_only | 8.000 | 0.038 | 0.006 | 63.000 | 32.000 | 5.000 | 0.000 |

## Captions

**Figure 1 (full tree versus leaves).** Full-tree versus leaf-only Beta-tree testing at the manuscript stopping threshold 4 log(n). Panel A shows power against the moment-matched Gaussian mixture, Panel B shows detection probability for the localized uniform-mixture alternative, and Panel C shows mean IoU conditional on rejection. Error bars in Panels A and B are pointwise 95% Monte Carlo intervals.

**Figure 2 (threshold sensitivity).** Sensitivity to the minimum-node-size threshold c log(n), c in {2,4,8}. Panel A shows global-alternative power, Panel B reports total node counts with maximum depth annotated, and Panel C reports localized IoU conditional on rejection.

**Figure 3 (high-dimensional depth).** Rejection probability in the targeted d=10 sparse-shift experiment by signal coordinate and stopping threshold. Error bars are pointwise 95% Monte Carlo intervals; the split-coordinate sets are reported separately to distinguish structural reach from power.

**Table 1 (size/tree complexity).** Empirical size and Beta-tree complexity under N_2(0,I_2), by sample size, tested-node collection, and minimum-node-size threshold.
