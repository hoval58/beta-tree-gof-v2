# R dependencies and setup

This document separates the dependencies of the reusable API from those used
by experiments. The repository does not require the project-local `.r-library`
directory for normal use.

## Reusable core

`R/load_beta_tree.R` sources the local implementation and installs nothing.
Exact-probability GOF with a researcher-supplied callback uses base R only.
The helper functions for multivariate Normal and Gaussian mixture rectangle
probabilities, and `beta_tree_mixture_select()`, require `mvtnorm`.

```r
install.packages("mvtnorm")
```

Core tree, confidence interval, and Monte Carlo Clopper-Pearson calculations
use base R. Plotting uses base `graphics` and `grDevices`.

## Experiment-specific packages

| Package | Used for | Recorded historical version |
|---|---|---|
| `mvtnorm` | Normal and Gaussian mixture rectangle probabilities; mixture experiments | 1.5.0 recorded for Experiment A; versions are not recorded for every run |
| `MASS` | Some legacy mixture experiment code | 7.3.65 recorded for Experiment A |
| `steinsampling` | KSD comparison | 0.1.2 in comparison validation and bundled project library |
| `copula` | Insurance `loss` dataset and copula utilities | Not recorded for the application; 1.1-7 was used in the documented reproduction environment |
| `gsl` | Loaded by the legacy insurance application (no GSL-specific call in the inspected computation) | Not recorded for the application; 2.1-9 was used in the documented reproduction environment |
| `ggplot2` | Legacy manuscript figure helpers | Not recorded for the original figures; 4.0.5 was used in the documented reproduction environment |

Base packages and recommended packages include `stats`, `graphics`,
`grDevices`, `utils`, `parallel`, and `MASS` where available. Projection-CvM,
Energy, bootstrap calibration, and plotting code should be checked in the
relevant experiment README; some are implemented locally rather than supplied
by packages bearing those names.

## KSD dependency and historical version

The repository includes a built project-local copy of `steinsampling` 0.1.2
for the completed comparison. CRAN currently lists 0.1.3, while 0.1.2 remains
in the CRAN archive. For a new environment, the current package is installed
with:

```r
install.packages("steinsampling")
```

That installs the current CRAN release and does not recreate the historical
run. For a historical reproduction, obtain the archived `steinsampling_0.1.2`
source tarball from the CRAN archive, install it into a user library, and
verify `packageVersion("steinsampling") == "0.1.2"`. The repo-local built
library is not a public installation mechanism and should not be distributed
as a package binary. Numerical equivalence across versions has not been
claimed.

Sources: [CRAN `steinsampling` index](https://cran.r-project.org/web/packages/steinsampling/index.html),
[CRAN `steinsampling` archive](https://cran.r-project.org/src/contrib/Archive/steinsampling/),
and the bundled `DESCRIPTION` file.

## Documented reproduction environment

For the original insurance application and plotting functions, packages were
installed from CRAN's Windows binary repository into a new isolated user
library outside the repository. The documented reproduction environment used `copula` 1.1-7, `gsl` 2.1-9,
and `ggplot2` 4.0.5, plus their runtime imports. The package source was
`https://cloud.r-project.org/bin/windows/contrib/4.5/`; these are current
reproduction versions, not the historical application environment.

Runtime imports observed in that isolated library were: `ADGofTest` 0.3,
`R6` 2.6.1, `RColorBrewer` 1.1-3, `S7` 1.0.1, `cli` 3.6.6, `colorspace`
2.1-4, `farver` 2.1.2, `glue` 1.8.1, `gtable` 0.3.6, `isoband` 0.3.0,
`labeling` 0.4.3, `lifecycle` 1.0.5, `numDeriv` 2016.8-1.1, `pcaPP` 2.0-7,
`pspline` 1.0-21, `rlang` 1.3.0, `scales` 1.4.0, `stabledist` 0.7-2,
`vctrs` 0.7.4, and `withr` 3.0.3. `mvtnorm` 1.5.0 was supplied by the
existing repository-local `.r-library`, not the isolated installation.

For a clean user installation, use a user-owned library and install only the
packages needed for the selected workflow:

```r
install.packages(c("mvtnorm", "copula", "ggplot2"))
```

The legacy application loads `gsl`, although the inspected application
probability calculations use explicit deterministic copula CDF formulas and
do not call a GSL function. The reproduction scripts accept the optional
`BETA_TREE_R_LIB` environment variable to add a user library via `.libPaths()`;
they do not hard-code a personal path or change system libraries. `steinsampling`
was not installed or used for these application reproductions; its historical 0.1.2 version remains
distinct from newer CRAN releases.

## Reproducibility limits

Recorded historical versions include R 4.5.3, `mvtnorm` 1.5.0, `MASS`
7.3.65, and `steinsampling` 0.1.2, but these are not a complete lockfile.
Versions for `copula` and `gsl`, several experiment dependencies, and some
historical R package sets are missing. Do not write a lockfile from the current
machine and label it as the historical environment. A future `renv` lockfile
would describe a newly selected reproduction environment only after authors
select and validate its exact package versions.

## Local library paths

The test runner conditionally adds `.r-library` to `.libPaths()`. Some
experiment scripts set a local library under
`simulations/gof_comparison/library`. These are machine-specific conveniences.
For new use, install the packages into a normal user library with R's package
installer and inspect `Rscript -e "print(.libPaths())"` before running an
experiment. No source entry point silently changes library paths or installs
packages.
