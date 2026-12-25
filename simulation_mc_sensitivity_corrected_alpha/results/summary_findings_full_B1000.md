# Corrected-alpha Monte Carlo sensitivity results

The corrected procedure assigns total error budget 0.05 to each of the Beta-tree and Clopper-Pearson interval families, giving a guaranteed global bound of 0.10.

| m/n | m | Type-I | MCSE | 95% CI | Power | MCSE | 95% CI | Median runtime (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2000 | 0.000 | 0.0000 | [0.0000, 0.0037] | 0.275 | 0.0141 | [0.2475, 0.3038] | 0.020 |
| 5 | 10000 | 0.000 | 0.0000 | [0.0000, 0.0037] | 0.882 | 0.0102 | [0.8604, 0.9013] | 0.050 |
| 10 | 20000 | 0.000 | 0.0000 | [0.0000, 0.0037] | 0.967 | 0.0056 | [0.9540, 0.9772] | 0.100 |
| 25 | 50000 | 0.004 | 0.0020 | [0.0011, 0.0102] | 0.994 | 0.0024 | [0.9870, 0.9978] | 0.230 |
| 50 | 100000 | 0.009 | 0.0030 | [0.0041, 0.0170] | 0.999 | 0.0010 | [0.9944, 1.0000] | 0.450 |

Compared with the previous implementation, corrected power changed from 0.416
to 0.275 at `m/n=1`, from 0.943 to 0.882 at `m/n=5`, from 0.988 to
0.967 at `m/n=10`, from 0.999 to 0.994 at `m/n=25`, and from 1.000 to
0.999 at `m/n=50`. Corrected type-I error was 0, 0, 0, 0.004, and
0.009, compared with 0, 0.001, 0.002, 0.007, and 0.015 previously.

The comparison is exactly paired. There were 241 previous rejections that
became acceptances after correction and no cases in the opposite direction,
which agrees with the interval-width monotonicity check.

`m/n=5` remains a reasonable computational compromise: it captures most of the
power gain over `m/n=1` (0.882 versus 0.275) at a median runtime of only 0.05
seconds per replicate. If power is the dominant criterion, `m/n=10` is also
attractive: it raises power to 0.967 while doubling the median runtime to 0.10
seconds. Gains beyond `m/n=10` are comparatively small.

The corrected procedure remains highly conservative under the exact null over
the entire investigated grid; increasing `m` reduces some conservativeness but
does not bring empirical type-I error close to the nominal 0.10.

Successful configuration-replicate evaluations: 10000; failures: 0.
