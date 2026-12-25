# Global GOF power under spatially localized alternatives

## Experimental design and implementation

This run used 1000 paired datasets per epsilon at n=500 and alpha=0.05.
The data distribution was `(1-epsilon) U([0,1]^2) + epsilon U([0.65,0.85]^2)`.
Beta-tree was applied on the original uniform scale, using the existing weighted-Bonferroni construction, stopping threshold `4 log(n)`, and rejection rule.
Projection-CvM used 64 fixed equally spaced directions. KSD used the existing Gaussian score, Gaussian RBF bandwidth rule, and 1,000 centered multinomial bootstrap replicates. Energy used the existing fixed-standard-Gaussian one-sample statistic.
Projection-CvM, KSD, and Energy were applied after the known coordinate-wise `qnorm` transformation and used the existing fully specified N2(0,I2) implementations. Projection-CvM and Energy reused 9,999 independent calibrated null statistics. All Monte Carlo and bootstrap p-values used the plus-one correction.
No null parameters were estimated. Competing-method power can depend on the chosen known transformation.

## Validation

Current-run validation passed: TRUE. Exact saved Beta-tree seeds, scores, decisions, and tree metadata were reused: TRUE.
The 50-replicate pilot invariance audit passed: TRUE. Maximum transformed-boundary, null-probability, and GOF-score discrepancies were 0, 1.11022302462516e-16, and 0, respectively.
No endpoint clipping was used; the qnorm stability check passed: TRUE.

## Results

Empirical type-I error at epsilon=0: Beta-tree 0.040; Projection-CvM 0.038; KSD 0.045; Energy 0.035.
Highest empirical rejection probability by epsilon: epsilon 0.00: KSD (0.045); epsilon 0.01: Beta-tree (0.055); epsilon 0.02: KSD (0.073); epsilon 0.04: KSD (0.210); epsilon 0.06: KSD (0.417); epsilon 0.08: Beta-tree (0.720); epsilon 0.10: Beta-tree (0.914).
Successful method evaluations: 28000; failed evaluations: 0.

Exact Clopper-Pearson intervals, MCSEs, and median runtimes are in `aggregated_power.csv`; paired Beta-tree-minus-competitor differences are in `paired_comparisons.csv`.

## Interpretation and limitations

This comparison concerns global rejection power only. The competing procedures do not return spatial regions comparable to Beta-tree flagged rectangles, so no artificial precision, recall, or IoU quantities were computed.
The finite grid and simulation size do not establish asymptotic dominance. Results should be interpreted for this null, affected rectangle, transformation, tuning, and sample size.

## Computation

Elapsed wall time was 1250.0 seconds using 10 workers. KSD used 1000 centered multinomial bootstrap replicates; Projection-CvM and Energy used 9999 independent calibrated null statistics.
Hardware reported by R: x86-64 (Windows 10 x64), processor `Intel64 Family 6 Model 186 Stepping 3, GenuineIntel`, 12 logical and 10 physical cores detected.
R: R version 4.5.3 (2026-03-11 ucrt); steinsampling: 0.1.2.
