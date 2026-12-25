# Global goodness-of-fit simulation study

## Design

The fully specified null was the bivariate standard normal distribution
`N_2(0, I_2)`. We used 1,000 independent replicates for each distribution and
sample size (`n = 250, 500, 1000`) and evaluated nominal levels 0.05 and 0.10
on the same generated datasets. The available repository implementation
contained only the Beta-tree test; consequently no competitor curves are
reported. Exact standard-normal rectangle probabilities were used throughout.

Monte Carlo standard errors are `sqrt(p_hat(1-p_hat)/1000)`. Reported 95%
Monte Carlo intervals are exact Clopper--Pearson binomial intervals.

## Empirical size

At nominal level 0.05, rejection rates were 0.041, 0.037, and 0.043 for
`n = 250, 500, 1000`, respectively. At nominal level 0.10, the corresponding
rates were 0.086, 0.071, and 0.085. Thus the test was mildly conservative in
these settings, especially at level 0.10, with no evidence of size inflation.

## Power at alpha = 0.05

### Location shift

Power increased monotonically with both the shift and sample size. For
`delta = 0.10`, power was 0.109, 0.219, and 0.405 as n increased. For
`delta = 0.20`, it was 0.481, 0.835, and 0.991. Power was at least 0.878 for
`delta = 0.30` and at least 0.993 for `delta = 0.40`.

### Correlation misspecification

Power also increased with rho and n. At `rho = 0.10`, power ranged from 0.072
to 0.185; at `rho = 0.20`, it increased from 0.242 to 0.840. For `rho = 0.30`,
power was 0.560, 0.909, and 1.000, and for `rho = 0.40` it was at least 0.861.

### Standardized heavy tails

The test had little power against the closest-to-Gaussian `t_30` alternative
(0.036--0.045), and limited power against `t_10` (0.033--0.140). Sensitivity
increased for `t_5`, from 0.139 at n = 250 to 0.871 at n = 1000. Power against
`t_3` was 0.940 at n = 250 and 1.000 for n = 500 and 1000. These results show
that mild tail departures are a relatively difficult setting.

### Moment-matched multimodality

This was the most difficult family. Power remained close to size for a = 0.25
and 0.50. At a = 0.70, power was 0.055, 0.077, and 0.147. It increased sharply
at a = 0.85 to 0.337, 0.680, and 0.974. Thus matching the first two moments can
substantially reduce sensitivity unless the mixture separation or sample size
is large.

No statements about comparative superiority are possible until validated
competitor methods are added to the method registry and run on the same seeded
datasets.

The supplementary alpha = 0.10 results show the same qualitative ordering.
Rejection rates are generally higher than at alpha = 0.05, while mild heavy-tail
and moment-matched mixture departures remain the least sensitive settings. The
complete numerical results for both levels are in `power_summary.csv`.

## Draft main-figure caption

**Figure X.** Empirical rejection probabilities of the Beta-tree goodness-of-fit
test under the fully specified null `N_2(0,I_2)` and four alternative families:
a shift `(delta,0)` in the mean, Gaussian correlation rho, covariance-standardized
bivariate Student t distributions, and a symmetric two-component Gaussian
mixture with mean zero and covariance `I_2`. Columns correspond to sample sizes
250, 500, and 1000; rows correspond to the four alternative families. Curves
show rejection proportions from 1,000 Monte Carlo replicates at nominal level
alpha = 0.05. The dotted horizontal line marks the nominal level. The Gaussian
reference point is shared across the four rows. Each curve represents one
available GOF method; only Beta-tree was implemented and validated in the
current repository.
