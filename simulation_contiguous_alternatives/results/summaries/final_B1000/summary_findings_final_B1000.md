# Contiguous Gaussian location-alternative results

Empirical rejection probabilities for `delta_n = c/sqrt(n)`:

| n | c | delta | Beta-tree | Projection-CvM | KSD | Energy |
|---:|---:|---:|---:|---:|---:|---:|
| 250 | 0 | 0.0000 | 0.041 | 0.056 | 0.057 | 0.054 |
| 250 | 1 | 0.0632 | 0.059 | 0.123 | 0.118 | 0.117 |
| 250 | 2 | 0.1265 | 0.172 | 0.384 | 0.346 | 0.390 |
| 250 | 3 | 0.1897 | 0.431 | 0.744 | 0.695 | 0.748 |
| 250 | 4 | 0.2530 | 0.715 | 0.937 | 0.913 | 0.942 |
| 500 | 0 | 0.0000 | 0.037 | 0.037 | 0.046 | 0.038 |
| 500 | 1 | 0.0447 | 0.069 | 0.128 | 0.135 | 0.138 |
| 500 | 2 | 0.0894 | 0.172 | 0.391 | 0.371 | 0.407 |
| 500 | 3 | 0.1342 | 0.393 | 0.732 | 0.688 | 0.744 |
| 500 | 4 | 0.1789 | 0.684 | 0.945 | 0.932 | 0.951 |
| 1000 | 0 | 0.0000 | 0.043 | 0.049 | 0.050 | 0.049 |
| 1000 | 1 | 0.0316 | 0.062 | 0.120 | 0.111 | 0.117 |
| 1000 | 2 | 0.0632 | 0.150 | 0.357 | 0.323 | 0.363 |
| 1000 | 3 | 0.0949 | 0.397 | 0.738 | 0.675 | 0.749 |
| 1000 | 4 | 0.1265 | 0.652 | 0.940 | 0.927 | 0.946 |

Successful method evaluations: 60000; failed method evaluations: 0.

The c=0 rows reuse the exactly compatible previous null results. Positive-c rows are newly simulated without interpolation. Finite-sample rejection probabilities are empirical findings and are not claims of asymptotic power or consistency.
