# Stage 5C original examples

This addendum records application and example reproductions completed after
the saved-result table audit. It supersedes earlier index statements that
said no Gaussian replicate bundle or insurance output existed.

## Gaussian illustration

`toy_example.R` specifies two indexed-seed experiments at n=1500 and
alpha=0.10, with seeds 1 through 1,000 reset separately for each replicate.
The Type-I run samples from N2((5,5), [[1,.5],[.5,1]]) and tests that same
null; the power run samples from that distribution and tests the shifted null
mean (5,5.15) with the same covariance. Use a fresh empty output directory:

```text
Rscript scripts/reproduce_original_toy_example_stage5c.R reproduced_results/stage5c/gaussian_example_rerun
```

| Condition | Rejects | Rate | MCSE | Manuscript | Rounded result |
|---|---:|---:|---:|---:|---|
| Type I | 69/1000 | 0.069 | 0.008014924 | 0.07 (about 0.008) | Match |
| Power | 937/1000 | 0.937 | 0.007683163 | 0.94 (about 0.008) | Match |

The run took about 267.56 seconds. Timing is specific to the current machine.
Replicate rows include condition, replicate, seed, score, rejection, and
elapsed time.

The original plot block in `plotting_toy_example.R` sets seed 5, samples the
same n=1500 Gaussian illustration, then displays its tree and the flagged
regions under the shifted null. The plotting-only driver evaluates selected
function definitions instead of sourcing the script's top-level example.
Run `Rscript scripts/reproduce_original_toy_figures_stage5c.R` with a fresh
empty output directory. They follow the
original data seed and plotting functions. Exact visual correspondence with
the submitted PDF could not be established without PDF text/image extraction
or a confirmed TeX build.

## Insurance application

The separate driver `scripts/reproduce_insurance_application_stage5c.R`
extracts only pure helpers from `real_data_example.R`; it does not source the
whole script or run its unrelated plotting example. It uses
`copula::loss` (1,500 rows), filters `censored == 0` (1,466 retained rows),
and forms average-rank pseudo-observations divided by n+1. The source
parameters and alpha=0.10 are preserved. Rectangle probabilities use
deterministic copula CDF inclusion-exclusion; the script has no recorded seed
and no random numerical integration.

```text
Rscript scripts/reproduce_insurance_application_stage5c.R reproduced_results/stage5c/insurance_application_rerun
```

The results are Clayton theta=.939, score=.9212598; Frank theta=3.143,
score=.9842520; and Gumbel-Hougaard theta=1/(1-.319), score=1. These round to
the manuscript values .92, .98, and 1.00. The same driver regenerates the
Clayton localization PNG/PDF and writes minimal significant rectangles and
session metadata to that directory. Main Table 4's parameter/code match and
the three score reproductions are distinct checks; only the latter were newly
computed here.

## Figure 4 and remaining limits

The mixture manuscript gives the overlapping mixture parameters and describes
k=2 and k=3 fits, but the original representative sample, seed, fitted
parameters, and plot-generation command are not saved. `mixture_example.R`
contains the 1,000-replicate experiment and no representative plotting block.
It was not sourced. A clearly labeled equivalent illustration was generated
from one newly designated overlapping-mixture dataset (seed 1, n=10,000),
using the documented k-means settings and original mixture parameters:

```text
Rscript scripts/reproduce_representative_mixture_figure_stage5c.R reproduced_results/stage5c/mixture_figure_equivalent_rerun
```

The k=2 and k=3 panels are in
`reproduced_results/stage5c/mixture_figure_equivalent/`. They are not an exact
regeneration of Figure 4 and must not replace the original manuscript asset
without author review. The expensive mixture recovery and candidate-range
experiments were not rerun.

No `pdftotext`, `pdfinfo`, `mutool`, local LaTeX compiler, or installed R PDF
extraction package was available in the Stage 5C environment. The TeX
numerical audit is complete, but PDF-to-TeX correspondence remains a separate
unresolved check.

## Isolated packages

R 4.5.3 (2026-03-11 ucrt) was used. `copula` 1.1-7, `gsl` 2.1-9,
`ggplot2` 4.0.5 and their runtime imports were installed from CRAN Windows
binaries into a new user library outside the repository. `mvtnorm` 1.5.0 was
read from the existing repository-local `.r-library`. These are current
Stage 5C versions; the original copula application's package versions were
not recorded. No package was installed into a default R library, and
`steinsampling` was not installed. The reproduction scripts accept an
optional `BETA_TREE_R_LIB` environment variable; otherwise they use the
standard R library paths.

## Attribution and licensing

The local source retains attribution to Qian Zhao. The upstream
[BetaTree repository](https://github.com/zq00/BetaTree) is identified by its
GitHub listing as AGPL-3.0; the exact upstream license text and the scope of
the local adaptations still need author review before selecting a license
for this repository. The public release also should not redistribute the
repository-local `steinsampling` package binary. Using packages as external
dependencies is distinct from redistributing their source or binaries.
Preserve notices for adapted code and each distributed dependency; request
author confirmation of ownership/permission for modified Beta-tree code
before release. The candidate now proposes AGPL-3.0-only for software. Confirm the upstream revision, adaptation scope, and contributor authority before redistribution; see the current README License section and NOTICE.

