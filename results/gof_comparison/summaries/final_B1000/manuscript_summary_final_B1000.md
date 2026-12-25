# Fully specified Gaussian-null GOF comparison

## Design

All methods test the same fully specified null, $H_0:F=N_2(0,I_2)$. No method estimates the mean or covariance from the observed sample. The study uses n = 250, 500, and 1000; alpha = 0.05 and 0.10; and 1000 paired outer replicates per configuration. Each method receives the same reconstructed dataset for every alternative, effect, n, and replicate, using the original deterministic Beta-tree seeds. Existing Beta-tree results are imported from the earlier final simulation rather than recomputed.

The alternatives are: location shifts $N_2((delta,0)^T,I_2)$ with delta = 0.10, 0.20, 0.30, 0.40; correlation alternatives with rho = 0.10, 0.20, 0.30, 0.40; standardized bivariate t alternatives with degrees of freedom 30, 10, 5, 3 and covariance $I_2$; and symmetric moment-matched Gaussian mixtures with a = 0.25, 0.50, 0.70, 0.85. The Gaussian null is included as the reference point.

## Implementations

- **Beta-tree.** The unchanged repository implementation constructs the Beta-tree with weighted Bonferroni simultaneous intervals and applies its existing global rejection rule.

- **Projection-CvM.** The implementation follows the average-projection Cramer-von Mises construction for a specified multivariate distribution (Cui, 2002). In two dimensions it averages the ordinary one-sample CvM statistic of $Phi(u^T X)$ over 64 fixed, equally spaced unoriented directions $u=(cos(theta),sin(theta))$, $theta=k*pi/64$. Right-tail p-values use 9,999 independent $N_2(0,I_2)$ calibration datasets at each n, with the plus-one Monte Carlo correction. Directions and calibration are fixed across alternatives; no observed-data parameter is fitted.

- **KSD.** `steinsampling` 0.1.2 function `ksd_u_test` is used with exact standard-normal score $nabla log p_0(x)=-x$, a Gaussian RBF kernel, and the package's default squared median pairwise-distance bandwidth. The statistic is $nU_n$ (off-diagonal U-statistic). P-values use 1,000 centered-multinomial bootstrap draws and the plus-one right-tail correction. The bandwidth rule is identical in every configuration.

- **Energy.** The standard one-sample energy statistic is evaluated directly against the known $N_2(0,I_2)$ null: $n[2 n^{-1} sum_i E||X_i-Y||-E||Y-Y'||-2 n^{-2} sum_{i<j}||X_i-X_j||]$. Both null expectations are analytic (the first is the mean of a Rice distribution and $E||Y-Y'||=sqrt(pi)$), so there is no finite reference-sample noise and no centering or covariance standardization of X. Right-tail p-values use the same 9,999-dataset parametric null-bank design as Projection-CvM.

## Empirical type-I error

| n | method | size_.05 | MCSE_.05 | size_.10 | MCSE_.10 |
| --- | --- | --- | --- | --- | --- |
| 250.000 | Beta-tree | 0.041 | 0.006 | 0.086 | 0.009 |
| 250.000 | Projection-CvM | 0.056 | 0.007 | 0.103 | 0.010 |
| 250.000 | KSD | 0.057 | 0.007 | 0.101 | 0.010 |
| 250.000 | Energy | 0.054 | 0.007 | 0.101 | 0.010 |
| 500.000 | Beta-tree | 0.037 | 0.006 | 0.071 | 0.008 |
| 500.000 | Projection-CvM | 0.037 | 0.006 | 0.080 | 0.009 |
| 500.000 | KSD | 0.046 | 0.007 | 0.102 | 0.010 |
| 500.000 | Energy | 0.038 | 0.006 | 0.081 | 0.009 |
| 1000.000 | Beta-tree | 0.043 | 0.006 | 0.085 | 0.009 |
| 1000.000 | Projection-CvM | 0.049 | 0.007 | 0.108 | 0.010 |
| 1000.000 | KSD | 0.050 | 0.007 | 0.109 | 0.010 |
| 1000.000 | Energy | 0.049 | 0.007 | 0.110 | 0.010 |

The following null estimates differ from nominal by more than two estimated Monte Carlo standard errors and should be considered when interpreting power:

| n | alpha | method | rejection_rate | MCSE | standardized_deviation |
| --- | --- | --- | --- | --- | --- |
| 500.000 | 0.050 | Beta-tree | 0.037 | 0.006 | -2.178 |
| 500.000 | 0.050 | Projection-CvM | 0.037 | 0.006 | -2.178 |
| 500.000 | 0.100 | Beta-tree | 0.071 | 0.008 | -3.571 |
| 500.000 | 0.100 | Projection-CvM | 0.080 | 0.009 | -2.331 |
| 500.000 | 0.100 | Energy | 0.081 | 0.009 | -2.202 |

## Power

Mean empirical power over the available non-null configurations within each alternative family is shown below. Configuration counts by family are: correlation = 12, heavy_tail = 12, location = 12, multimodality = 12.

| alternative | method | rejection_rate |
| --- | --- | --- |
| location | Beta-tree | 0.743 |
| location | Projection-CvM | 0.854 |
| location | KSD | 0.841 |
| location | Energy | 0.857 |
| correlation | Beta-tree | 0.603 |
| correlation | Projection-CvM | 0.350 |
| correlation | KSD | 0.718 |
| correlation | Energy | 0.459 |
| heavy_tail | Beta-tree | 0.393 |
| heavy_tail | Projection-CvM | 0.469 |
| heavy_tail | KSD | 0.595 |
| heavy_tail | Energy | 0.493 |
| multimodality | Beta-tree | 0.208 |
| multimodality | Projection-CvM | 0.176 |
| multimodality | KSD | 0.163 |
| multimodality | Energy | 0.184 |

The largest observed competitor advantages over Beta-tree at alpha = 0.05 are:

| alternative | effect_label | n | method | Beta_tree_power | rejection_rate | difference_vs_Beta_tree |
| --- | --- | --- | --- | --- | --- | --- |
| heavy_tail | t5 | 250.000 | KSD | 0.139 | 0.850 | 0.711 |
| heavy_tail | t5 | 500.000 | KSD | 0.404 | 0.992 | 0.588 |
| heavy_tail | t10 | 1000.000 | KSD | 0.140 | 0.643 | 0.503 |
| heavy_tail | t5 | 500.000 | Energy | 0.404 | 0.890 | 0.486 |
| location | 0.10 | 1000.000 | Energy | 0.405 | 0.801 | 0.396 |
| heavy_tail | t5 | 500.000 | Projection-CvM | 0.404 | 0.793 | 0.389 |
| location | 0.10 | 1000.000 | Projection-CvM | 0.405 | 0.784 | 0.379 |
| location | 0.10 | 1000.000 | KSD | 0.405 | 0.748 | 0.343 |

The largest observed Beta-tree advantages over an individual competitor at alpha = 0.05 are:

| alternative | effect_label | n | method | Beta_tree_power | rejection_rate | difference_vs_Beta_tree |
| --- | --- | --- | --- | --- | --- | --- |
| correlation | 0.30 | 500.000 | Projection-CvM | 0.909 | 0.328 | -0.581 |
| correlation | 0.20 | 1000.000 | Projection-CvM | 0.840 | 0.264 | -0.576 |
| correlation | 0.40 | 250.000 | Projection-CvM | 0.861 | 0.307 | -0.554 |
| correlation | 0.30 | 250.000 | Projection-CvM | 0.560 | 0.153 | -0.407 |
| correlation | 0.20 | 500.000 | Projection-CvM | 0.451 | 0.096 | -0.355 |
| multimodality | 0.85 | 500.000 | KSD | 0.680 | 0.360 | -0.320 |
| correlation | 0.30 | 250.000 | Energy | 0.560 | 0.242 | -0.318 |
| correlation | 0.20 | 1000.000 | Energy | 0.840 | 0.538 | -0.302 |

These are descriptive paired Monte Carlo comparisons. A difference in empirical power should not be read as universal dominance, and closely spaced curves are compatible with Monte Carlo variation.

## Runtime

Median per-dataset runtime under the null (seconds; alpha = 0.05 rows are used to avoid double-counting the shared competitor calculation):

| method | n | median_runtime_seconds |
| --- | --- | --- |
| Beta-tree | 250.0000 | 0.0000 |
| Beta-tree | 500.0000 | 0.0000 |
| Beta-tree | 1000.0000 | 0.0100 |
| Projection-CvM | 250.0000 | 0.0300 |
| Projection-CvM | 500.0000 | 0.0900 |
| Projection-CvM | 1000.0000 | 0.1100 |
| KSD | 250.0000 | 0.4100 |
| KSD | 500.0000 | 2.5600 |
| KSD | 1000.0000 | 7.7700 |
| Energy | 250.0000 | 0.0000 |
| Energy | 500.0000 | 0.0200 |
| Energy | 1000.0000 | 0.0300 |

The final table contains 0 recorded method failures across aggregated configurations. Failures, if any, remain in the raw results and are excluded from the successful-replicate denominator rather than silently discarded.

## Limitations

The comparison is limited to a bivariate, fully specified standard-normal null and four pre-specified alternative grids. Projection integration is approximated by 64 deterministic directions. Projection-CvM and Energy p-values have finite parametric-calibration error, and KSD p-values have finite bootstrap error. KSD's median bandwidth is a standard fixed rule but is not uniformly optimal over alternatives. Runtime comparisons depend on this R implementation and hardware. No localization comparison is made because the competitors do not return regions comparable to Beta-tree rectangles.

## Figure and table captions

**Main power figure (alpha = 0.05).** Empirical rejection probabilities for the fully specified null $N_2(0,I_2)$ under location shifts, correlation misspecification, standardized heavy-tailed alternatives, and moment-matched symmetric Gaussian mixtures. Curves compare Beta-tree, projection-averaged Cramer-von Mises, Kernel Stein Discrepancy, and energy-distance tests on the same simulated datasets. The horizontal dotted line marks the nominal level; each point is based on 1,000 outer replicates.

**Supplementary power figure (alpha = 0.10).** Empirical rejection probabilities for the same fully specified Gaussian-null comparison at nominal level 0.10. Methods, alternatives, sample sizes, paired datasets, and plotting conventions are identical to the main figure.

**Empirical-size table.** Empirical type-I error and Monte Carlo standard errors for four goodness-of-fit procedures under the fully specified $N_2(0,I_2)$ null, based on 1,000 paired replicates per sample size.

## References for competitor definitions

- Cui, H. (2002). A new test of goodness of fit for multivariate distributions. *Chinese Science Bulletin*, 47, 1305-1309. https://doi.org/10.1360/02ys9061

- Liu, Q., Lee, J., and Jordan, M. (2016). A kernelized Stein discrepancy for goodness-of-fit tests. *Proceedings of ICML*. https://proceedings.mlr.press/v48/liub16.html

- Szekely, G. J. and Rizzo, M. L. (2005). A new test for multivariate normality. *Journal of Multivariate Analysis*, 93, 58-80. https://doi.org/10.1016/j.jmva.2003.12.002
