# Spatially localized alternatives: manuscript-ready simulation summary

## Design

The fully specified null was Uniform([0,1]^2). Under the alternative, F_{epsilon,A} = (1-epsilon) Uniform([0,1]^2) + epsilon Uniform(A). Equivalently, its density is 1-epsilon outside A and 1-epsilon+epsilon/area(A) inside A. Thus its total probability in A is (1-epsilon) area(A)+epsilon.

The primary affected set was A_medium = [0.65,0.85] x [0.65,0.85], with area 0.04. The optional comparable sets were A_large = [0.55,0.95] x [0.55,0.95] (area 0.16) and A_small = [0.70,0.80] x [0.70,0.80] (area 0.01).

The main experiment used n = 250, 500, 1000; epsilon = 0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10; alpha = 0.05; and 1000 Monte Carlo replicates per configuration.

Detection is the unconditional rejection rate. Precision, recall, and IoU below are means conditional on rejection, using the union of the minimal significant Beta-tree rectangles. Non-rejections remain in the raw output and receive unconditional IoU zero.

## Main detection and localization results

| n | epsilon | rejection (MCSE) | precision | recall | IoU | mean area(Ahat) |
|---:|---:|---:|---:|---:|---:|---:|
| 250 | 0.00 | 0.037 (0.006) | 0.036 | 0.292 | 0.036 | 0.259 |
| 250 | 0.01 | 0.038 (0.006) | 0.044 | 0.225 | 0.042 | 0.223 |
| 250 | 0.02 | 0.049 (0.007) | 0.073 | 0.300 | 0.058 | 0.246 |
| 250 | 0.04 | 0.094 (0.009) | 0.127 | 0.486 | 0.108 | 0.225 |
| 250 | 0.06 | 0.213 (0.013) | 0.176 | 0.662 | 0.148 | 0.242 |
| 250 | 0.08 | 0.397 (0.015) | 0.214 | 0.678 | 0.166 | 0.227 |
| 250 | 0.10 | 0.628 (0.015) | 0.225 | 0.593 | 0.158 | 0.232 |
| 500 | 0.00 | 0.040 (0.006) | 0.045 | 0.187 | 0.038 | 0.119 |
| 500 | 0.01 | 0.055 (0.007) | 0.049 | 0.164 | 0.027 | 0.166 |
| 500 | 0.02 | 0.059 (0.007) | 0.075 | 0.328 | 0.056 | 0.213 |
| 500 | 0.04 | 0.183 (0.012) | 0.178 | 0.576 | 0.119 | 0.224 |
| 500 | 0.06 | 0.402 (0.016) | 0.274 | 0.559 | 0.144 | 0.218 |
| 500 | 0.08 | 0.720 (0.014) | 0.340 | 0.461 | 0.148 | 0.211 |
| 500 | 0.10 | 0.914 (0.009) | 0.410 | 0.417 | 0.167 | 0.215 |
| 1000 | 0.00 | 0.026 (0.005) | 0.062 | 0.168 | 0.038 | 0.151 |
| 1000 | 0.01 | 0.046 (0.007) | 0.116 | 0.183 | 0.039 | 0.156 |
| 1000 | 0.02 | 0.095 (0.009) | 0.273 | 0.321 | 0.082 | 0.144 |
| 1000 | 0.04 | 0.414 (0.016) | 0.501 | 0.387 | 0.124 | 0.146 |
| 1000 | 0.06 | 0.859 (0.011) | 0.575 | 0.326 | 0.152 | 0.138 |
| 1000 | 0.08 | 0.991 (0.003) | 0.421 | 0.369 | 0.161 | 0.225 |
| 1000 | 0.10 | 0.999 (0.001) | 0.240 | 0.426 | 0.121 | 0.327 |

Detection increased strongly with epsilon and n. At epsilon=0.06, rejection rates were 0.213, 0.402, and 0.859 for n=250, 500, and 1000; at epsilon=0.10 they were 0.628, 0.914, and 0.999. Null rejection estimates ranged from 0.026 to 0.040. Conditional localization was much less monotone than detection: the largest conditional mean IoU in the main grid was 0.167. This distinction is important—the procedure can detect concentrated excess mass reliably before its minimal significant rectangles closely recover the affected set.

## Region-size sensitivity

At n=500, the compact results were:

| region | area | epsilon | rejection | conditional IoU |
|:---|---:|---:|---:|---:|
| large | 0.16 | 0.04 | 0.175 | 0.351 |
| large | 0.16 | 0.08 | 0.590 | 0.406 |
| large | 0.16 | 0.10 | 0.810 | 0.392 |
| medium | 0.04 | 0.04 | 0.175 | 0.117 |
| medium | 0.04 | 0.08 | 0.740 | 0.174 |
| medium | 0.04 | 0.10 | 0.895 | 0.153 |
| small | 0.01 | 0.04 | 0.180 | 0.122 |
| small | 0.01 | 0.08 | 0.930 | 0.198 |
| small | 0.01 | 0.10 | 0.975 | 0.154 |

At fixed mixture weight, the smaller region was generally easier to detect because the same injected mass produced a larger density increase. This did not translate into uniformly better set recovery: at n=500 and epsilon=0.08, rejection rose from 0.590 for the large region to 0.930 for the small region, whereas conditional mean IoU fell from 0.406 to 0.198.

## Local n^{-1/2} sensitivity

Here epsilon_n = c/sqrt(n) for the medium rectangle.

| n | c | epsilon_n | rejection (MCSE) |
|---:|---:|---:|---:|
| 250 | 0.5 | 0.03162 | 0.070 (0.008) |
| 250 | 1.0 | 0.06325 | 0.244 (0.014) |
| 250 | 2.0 | 0.12649 | 0.865 (0.011) |
| 250 | 3.0 | 0.18974 | 1.000 (0.000) |
| 500 | 0.5 | 0.02236 | 0.086 (0.009) |
| 500 | 1.0 | 0.04472 | 0.207 (0.013) |
| 500 | 2.0 | 0.08944 | 0.812 (0.012) |
| 500 | 3.0 | 0.13416 | 0.996 (0.002) |
| 1000 | 0.5 | 0.01581 | 0.063 (0.008) |
| 1000 | 1.0 | 0.03162 | 0.236 (0.013) |
| 1000 | 2.0 | 0.06325 | 0.890 (0.010) |
| 1000 | 3.0 | 0.09487 | 1.000 (0.000) |

The c grid spans nearly null behavior through saturation: c=0.5 gave rejection rates 0.063--0.086, c=1 gave 0.207--0.244, c=2 gave 0.812--0.890, and c=3 gave 0.996--1.000. Thus c=3 is too strong for fine power comparisons but is retained as a documented high-power endpoint.

## Limitations

Localization is constrained to the data-adaptive Beta-tree rectangles and to the paper's minimal-significance rule; it is not an estimator optimized directly for set recovery. Conditional localization summaries can be unstable in configurations with few rejections, especially at epsilon=0 or very weak departures. The injected component adds mass throughout A but also reduces density outside A, so the distributional departure is not supported only on A even though A is the known excess-mass region.

## Figure captions

**Figure 1 (detection power).** Empirical rejection probability of the Beta-tree goodness-of-fit test under F_{epsilon,A}, with A=[0.65,0.85]^2 and nominal alpha=0.05. Panels show sample sizes; vertical bars are pointwise +/-1.96 Monte Carlo standard errors, and the dashed line marks alpha=0.05.

**Figure 2 (localization accuracy).** Conditional mean precision and recall for the union of minimal significant Beta-tree rectangles. Metrics are summarized only among replicates in which the global Beta-tree test rejects.

**Figure 3 (example localizations).** Observed samples and minimal significant Beta-tree rectangles for weak, moderate, and strong localized departures at n=500. The blue dashed boundary is the true excess-mass rectangle and red boundaries are minimal significant rectangles. Within each pre-specified epsilon setting, the shown replicate has IoU closest to the median among rejecting runs.

