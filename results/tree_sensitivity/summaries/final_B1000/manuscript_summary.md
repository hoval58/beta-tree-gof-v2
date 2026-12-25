# Beta-tree construction sensitivity

## Scope and implementation

This experiment changes only the tested node collection and the minimum-node-size threshold. It does not change the median splitting rule, add a competitor, or redesign the method. The original pruning procedure was not included because no pruning implementation exists in the repository and adding one would require separate inferential treatment.

The existing strict stopping rule was parameterized from `node_count < 4 log(n)` to `node_count < c log(n)`, with natural logarithm and c in {2,4,8}. The root is retained in total tree counts, matching the repository convention, but receives level zero and is not tested. At an internal node of depth h (root depth 0), the split coordinate is `(h mod d)+1`. Thus maximum node depth D means splits occurred at internal depths 0,...,D-1.

For a tree with maximum depth D and m_h tested nodes at depth h, the full-tree local level is

`alpha_h = alpha / [(D-h+2) m_h S_D]`, where `S_D = sum_{r=2}^{D+1} 1/r`.

This exactly reproduces the manuscript weighted-Bonferroni implementation and sums to alpha over all non-root nodes. For leaves only, the same depth preference is normalized over leaf-containing depths and divided equally over leaves at each such depth. This also sums to alpha. In the trees studied here all leaves occur at the same depth, so each leaf receives `alpha / number_of_leaves`. At c=4, this raises the leaf-level alpha from 0.000539 to 0.001563 for n=500 (2.90-fold) and from approximately 0.000245 to 0.000781 for n=1000 (3.19-fold).

The leaf-only recalibration is inferentially clean here because terminal status is determined only by deterministic rank-split node counts, n, and the prespecified stopping threshold; it is not selected using significance outcomes or rectangle probabilities.

Minimal significant rectangles and localization metrics use the existing validated implementation: among significant tested rectangles, any rectangle strictly containing another significant rectangle is removed; A-hat is the union of the remaining rectangles; and precision, recall, IoU, and area are computed by the existing exact rectangle-union/intersection calculations.

## Direct answers

1. **Does retaining internal nodes improve global detection power?** Sometimes, but not uniformly. At the primary c=4 threshold, full-minus-leaf power differences for a=0.70 were 0.000 (n=500) and +0.049 (n=1000); for a=0.85 they were -0.055 and +0.133. Internal nodes therefore materially helped at n=1000, while the leaf-only allocation was better for the stronger n=500 case.

2. **Does retaining internal nodes improve localized-departure detection?** Usually. At c=4, full-minus-leaf detection differences were +0.064 and +0.124 for n=500 at epsilon 0.04 and 0.08, and +0.009 and +0.007 for n=1000. The small n=1000 differences occur because leaf-only detection catches up at c=4; at c=2 the corresponding full-tree advantages were +0.235 and +0.413.

3. **Does retaining internal nodes improve localization accuracy?** It strongly improves recall but reduces precision. At c=4, full-minus-leaf recall differences were +0.459, +0.260, +0.254, and +0.074 for (n,epsilon)=(500,0.04),(500,0.08),(1000,0.04),(1000,0.08). Precision differences were -0.126, -0.298, -0.374, and -0.465. IoU differences were +0.035, -0.051, -0.007, and -0.112. Thus internal nodes produce broader multiscale/localized coverage, not uniformly better set estimation by IoU.

4. **How much multiplicity cost is incurred by the full tree?** At c=4, the full procedure tests 62 versus 32 rectangles for n=500 and 126 versus 64 for n=1000. The resulting leaf-level alpha is about 2.90 and 3.19 times larger under leaf-only testing. Despite this cost, internal nodes can add substantial power when departures align with coarser rectangles; the observed power differences therefore have both signs.

5. **How sensitive are size and power to 4 log n?** Full-tree size was stable across thresholds: 0.044, 0.044, 0.042 for n=500 and 0.023, 0.020, 0.021 for n=1000 at c=2,4,8. Leaf-only size was 0.049, 0.049, 0.059 and 0.042, 0.042, 0.038. Power was not monotone. For example, full-tree multimodal power at n=500,a=0.85 was 0.654, 0.680, 0.589, whereas at n=1000,a=0.70 it was 0.149, 0.153, 0.167. Localized full-tree detection at n=1000,epsilon=0.04 was 0.358, 0.403, 0.331. The threshold matters for some configurations, especially leaf-only localization, but no threshold dominates.

6. **How does the threshold affect tree depth?** Moving from 8 to 4 to 2 log n doubles the tree at each step. For n=500, nodes/leaves/depth change 31/16/4 -> 63/32/5 -> 127/64/6. For n=1000 they change 63/32/5 -> 127/64/6 -> 255/128/7.

7. **Does lowering the threshold alleviate the inability to detect later-coordinate signals?** Only partly in structural terms and not for coordinate 10. In d=10, c=8,4,2 use split coordinates {1,...,5}, {1,...,6}, and {1,...,7}. None reaches coordinate 10. Rejection probabilities for a delta=0.20 shift in coordinate 10 were 0.043, 0.038, and 0.037 for c=8,4,2, all near the conservative null rate. Lowering the threshold therefore does not solve the coordinate-10 limitation at n=1000. For coordinate 5, power was 0.162, 0.157, and 0.144; for coordinate 1 it was 0.983, 0.982, and 0.981, showing no power gain from the deeper tree and no meaningful loss for coordinate 1 beyond the extra multiplicity and runtime.

8. **What runtime cost is associated with deeper trees?** Runtime approximately tracks node count. Under the d=10 check, mean per-replicate runtime was about 0.033 seconds at c=8, 0.065 at c=4, and 0.129 at c=2. Thus each one-level deepening roughly doubled runtime. Two-dimensional fits show the same pattern at smaller absolute times.

9. **Is 4 log n empirically defensible?** It is defensible as a middle-complexity default: it gives intermediate depth and runtime, stable full-tree size, and often power close to or above the alternatives. It is not empirically optimal in every configuration. The full procedure is conservative at n=1000 for all three thresholds, and detection/localization can be meaningfully sensitive to c and to whether internal nodes are retained. The results support reporting 4 log n as a pragmatic default accompanied by this sensitivity analysis, not as a universally optimal choice.

## Size and complexity table

See `size_tree_complexity_table.md`. The table title is: **Table S1. Empirical size and Beta-tree complexity under the fully specified null.**

## Figure captions

**Figure 1 (all nodes versus leaves).** Full-tree versus leaf-only Beta-tree sensitivity at the manuscript stopping threshold 4 log n. Panel A shows power against the moment-matched symmetric Gaussian mixture, Panel B shows detection probability for the localized uniform-mixture alternative with A=[0.65,0.85]^2, and Panel C shows intersection-over-union of the union of minimal significant rectangles with A, conditional on rejection. Color and point shape identify the tested node collection; line type identifies sample size. Each point uses B=1000 replicates at alpha=0.05.

**Figure 2 (threshold sensitivity).** Sensitivity to the minimum-node-size threshold c log n for c in {2,4,8}. Panels A and C show localized detection and conditional localization IoU at epsilon=0.04; Panel B reports total tree size, with maximum node depth D annotated at each point. Smaller c produces a deeper tree with more simultaneous comparisons, but neither detection nor localization changes monotonically. Each point uses B=1000 replicates at alpha=0.05.

**Figure 3 (high-dimensional depth check).** Targeted high-dimensional depth check for N10(delta e_j,I10), with n=1000, delta=0.20, and j in {1,5,10}. Curves compare stopping thresholds; legend annotations give maximum node depth. The corresponding split-coordinate sets are 1:7, 1:6, and 1:5 for thresholds 2 log n, 4 log n, and 8 log n. Lowering the threshold therefore reaches coordinate 7 but not coordinate 10. Each point uses B=1000 replicates at alpha=0.05.

## Reproducibility

The raw final output contains 69,000 rows, one per replicate/configuration, and has zero failures. Dataset seeds are a stable integer hash of `tree_sensitivity_v1`, experiment, n, effect, signal coordinate, and replicate. The seed deliberately excludes tree variant and threshold so comparisons are paired. Long runs checkpoint each data task every 10 replicates. The core `beta_tree_functions.R` file was not changed by this study.

From the repository root, run:

```powershell
Rscript "Clean code paper\simulations\tree_sensitivity\validate_tree_sensitivity.R"
Rscript "Clean code paper\simulations\tree_sensitivity\run_tree_sensitivity.R" pilot 100 pilot_B100
Rscript "Clean code paper\simulations\tree_sensitivity\validate_run_results.R" pilot_B100
Rscript "Clean code paper\simulations\tree_sensitivity\summarize_tree_sensitivity.R" pilot_B100
Rscript "Clean code paper\simulations\tree_sensitivity\run_tree_sensitivity.R" final 1000 final_B1000
Rscript "Clean code paper\simulations\tree_sensitivity\validate_run_results.R" final_B1000
Rscript "Clean code paper\simulations\tree_sensitivity\summarize_tree_sensitivity.R" final_B1000
Rscript "Clean code paper\simulations\tree_sensitivity\make_figures.R" final_B1000
```

Session and package information is stored in `results/tree_sensitivity/raw/final_B1000/session_info_final_B1000.txt`.
