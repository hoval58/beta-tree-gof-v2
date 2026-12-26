# Computational Metadata

This document describes the computational environments, software dependencies, simulation settings, random number generation, and available runtime information associated with the paper:

**[Beta-trees for testing multivariate goodness-of-fit and localizing deviations from a model](https://arxiv.org/abs/2606.29021)**  
Valérie N. P. Ho and Guenther Walther

The information is based on the recorded experiment configurations, session information, and saved computational metadata.

For instructions on reproducing individual numerical results, see the [Reproduction Guide](REPRODUCTION_INDEX.md). A structured inventory of the experiments and their associated files is available in the [Experiment Manifest](experiment_manifest.csv).

## Contents

- [Software requirements](#software-requirements)
- [Package dependencies](#package-dependencies)
- [Simulation settings and computational environments](#simulation-settings-and-computational-environments)
- [Random number generation](#random-number-generation)
- [Calibration and bootstrap settings](#calibration-and-bootstrap-settings)
- [Computational requirements and runtimes](#computational-requirements-and-runtimes)
- [Illustrative examples and applications](#illustrative-examples-and-applications)
- [Parallel computation](#parallel-computation)
- [Recording your computational environment](#recording-your-computational-environment)
- [Reproducibility considerations](#reproducibility-considerations)

## Software requirements

The implementation and numerical experiments are written in R.

The reusable Beta-tree implementation targets R 4.0 or later and has been tested with R 4.5.3.

Most of the simulation studies have recorded session information for:

- **R version:** 4.5.3 (2026-03-11 ucrt).
- **Platform:** `x86_64-w64-mingw32/x64`.
- **Operating system:** Windows 11, 64-bit.

The precise computational environment varies by experiment. Experiment-specific session records and metadata should be consulted when reproducing historical runs.

The core goodness-of-fit procedure requires only base R when rectangle probabilities are supplied through a user-defined function.

The implementation does not require installation as a separate R package.

## Package dependencies

The following packages are used by the reusable implementation, simulation studies, or applications.

| Package | Purpose | Recorded version, where available |
|---|---|---|
| `mvtnorm` | Multivariate Gaussian rectangle probabilities and Gaussian mixture probabilities | 1.5.0 |
| `steinsampling` | Kernel Stein discrepancy comparisons | 0.1.2 |
| `MASS` | Experiment-specific statistical routines | 7.3.65 |
| `copula` | Copula probability calculations and insurance dataset | 1.1-7 in the application reproduction environment |
| `gsl` | Numerical routines used by the application dependencies | 2.1-9 in the application reproduction environment |
| `ggplot2` | Figure generation | 4.0.5 in the application reproduction environment |

The recorded versions do not constitute a complete repository-wide package lockfile. In particular, versions recorded for the illustrative-example and application reproduction environment are not necessarily those used for the original experiments.

### Installing dependencies

For Gaussian rectangle probabilities and Gaussian mixture model selection:

```r
install.packages("mvtnorm")
```

For the additional simulation studies and applications, install the packages required by the relevant experiment.

For example:

```r
install.packages(c("MASS", "copula", "gsl", "ggplot2"))
```

Consult the individual experiment documentation before installing additional dependencies or launching simulations.

The loader and reproduction utilities do not install packages automatically.

### Kernel Stein discrepancy comparisons

The historical kernel Stein discrepancy (KSD) experiments used `steinsampling` version 0.1.2.

Readers seeking to reproduce these experiments should use the recorded version rather than assuming that the latest package release has identical numerical behavior.

Package information and archived releases are available at:

- [CRAN package page: steinsampling](https://cran.r-project.org/web/packages/steinsampling/index.html)
- [CRAN archive: steinsampling](https://cran.r-project.org/src/contrib/Archive/steinsampling/)

After installation, verify the package version using:

```r
packageVersion("steinsampling")
```

Other versions may be suitable for new analyses but need not reproduce the historical numerical results exactly.

## Simulation settings and computational environments

The following table summarizes the computational settings recorded for the principal simulation studies.

| Study | Recorded environment and settings |
|---|---|
| Global GOF | R 4.5.3; deterministic dataset seeds indexed by alternative family, effect size, sample size, and replicate. Significance levels share the same simulated datasets. |
| Global GOF comparisons | R 4.5.3; `steinsampling` 0.1.2; 64 projection directions; 1,000 KSD bootstrap replicates; 9,999 null calibration simulations per sample size; six workers. |
| Main localization study | R 4.5.3; saved dataset seeds and fingerprints. Associated computational records include `steinsampling` 0.1.2, 9,999 calibration simulations, 1,000 KSD bootstrap replicates, and ten workers. |
| Localized GOF comparisons (Experiment B) | R 4.5.3; Windows 11 x64, build 26300; 9,999 calibration simulations; 1,000 KSD bootstrap replicates; ten workers. |
| Dimension, orientation, and ordering | R 4.5.3; Windows session records available for individual sub-runs; eight workers recorded for the main phase. |
| Tree construction sensitivity | R 4.5.3; 1,000 replicates per configuration; significance level 0.05. |
| Contiguous alternatives | R 4.5.3; Windows 11 x64, build 26300; six workers; 1,000 KSD bootstrap replicates; 9,999 null calibration simulations; significance level 0.05. |
| Monte Carlo sample-size sensitivity | R 4.5.3; observed sample size 2,000; global significance level 0.10, divided equally between the Beta-tree and Clopper–Pearson interval families. |
| Gaussian mixture candidate-range sensitivity (Experiment A) | `mvtnorm` 1.5.0; `MASS` 7.3.65; replicate-indexed dataset seeds; k-means with 25 random initializations; cached candidate scores. |

More detailed information is stored in the experiment-specific configuration files, session records, and result metadata.

### Location of computational records

| Study | Saved metadata and result directory |
|---|---|
| Global GOF | `results/global_gof/raw/final_B1000/` |
| Global GOF comparisons | `results/gof_comparison/` |
| Main localization study | `results/localized_alternatives/` |
| Localized GOF comparisons | `simulation_localized_comparison/results/` |
| Dimension, orientation, and ordering | `results/dimension_orientation/raw/` |
| Tree construction sensitivity | `results/tree_sensitivity/raw/final_B1000/` |
| Contiguous alternatives | `simulation_contiguous_alternatives/results/` |
| Monte Carlo sample-size sensitivity | `simulation_mc_sensitivity_corrected_alpha/results/` |
| Gaussian mixture candidate-range sensitivity | `results/mixture_candidate_sensitivity/final_B1000/` |

Available computational records include session information, experiment configurations, per-run metadata, calibration identifiers and checksums, method-specific seeds, and checkpoint information.

The availability of these records varies by experiment.

## Random number generation

### Simulation dataset seeds

The simulation studies use experiment-specific seed schemes to support reproducibility and paired comparisons.

Where applicable, dataset seeds are indexed by quantities such as:

- Alternative family.
- Departure magnitude.
- Sample size.
- Replicate number.

The exact seed definitions are available in the corresponding experiment configuration files and simulation utilities.

For the global GOF experiments, the significance level is not included in the dataset seed. Consequently, evaluations at different significance levels use the same simulated observations.

### Paired simulation designs

Several experiments use paired designs to compare procedures or configurations on the same simulated datasets.

These include comparisons of competing GOF procedures, coordinate permutations, full-tree and leaf-only procedures, and candidate ranges for Gaussian mixture model selection.

When reproducing these experiments, preserve the original pairing and seed conventions. Generating separate datasets for each procedure would change the experimental design.

### Monte Carlo null sampling

The Monte Carlo sample-size sensitivity study uses separate seed schemes for the observed data and simulated null observations.

The recorded seed definitions include:

- Observed-data seed: the replicate number.
- Monte Carlo base seed: `100000 + replicate`.
- Additional Monte Carlo seed formulas defined in the experiment utilities.

The complete implementation is available in:

```text
simulation_mc_sensitivity_corrected_alpha/scripts/corrected_alpha_utils.R
```

The Monte Carlo sample is generated independently of the observed sample.

### Contiguous alternatives

The seed scheme for the contiguous-alternative experiment is defined in:

```text
simulation_contiguous_alternatives/scripts/contiguous_utils.R
```

The null configuration (`c = 0`) reuses the existing null results from the global GOF comparison study.

These reused results are not additional independent null simulations.

### Gaussian mixture model selection

Gaussian mixture fitting uses the Hartigan–Wong k-means algorithm with 25 random initializations (`nstart = 25`) and the default maximum of 10 iterations.

The fitted mixture parameters depend on the resulting cluster assignments.

Multivariate Gaussian probability calculations performed by `mvtnorm::pmvnorm()` may also involve randomized numerical integration.

Consequently, reproducibility can depend on:

- The initial random seed.
- The number and order of candidate mixture models.
- The early-stopping rule.
- The numerical integration settings.
- R and package versions.

The candidate-range sensitivity experiment uses an experiment-specific caching scheme to preserve the paired baseline comparisons. Candidates with at least two components are evaluated using the recorded baseline sequence, while the one-component candidate is computed separately.

This allows candidate-range comparisons to be reconstructed from saved GOF scores without repeating all model fits.

The general-purpose mixture-selection interface evaluates candidates in increasing order, as described in the [User Guide](USER_GUIDE.md).

## Calibration and bootstrap settings

The principal global and localized comparisons use the following settings for the competing GOF procedures.

| Procedure | Computational setting |
|---|---|
| Projection-based Cramér–von Mises | 64 projection directions |
| Kernel Stein discrepancy | 1,000 bootstrap replicates |
| Projection-based and energy-distance tests | 9,999 null calibration simulations per sample size |

The saved null calibration results for the global comparison are available in:

```text
results/gof_comparison/calibration/final_M9999/
```

These calibration inputs are retained to support reproduction without repeating the calibration simulations.

The experiment scripts and configuration files provide the corresponding implementation details.

For the Beta-tree Monte Carlo procedure, the global significance budget is divided equally between the Beta-tree confidence interval family and the Clopper–Pearson confidence interval family.

For the reported Monte Carlo sensitivity experiment, the global significance level is 0.10, with 0.05 allocated to each family.

## Computational requirements and runtimes

The reusable GOF functions, standalone examples, and unit tests can be run on a standard personal computer.

The complete simulation studies require substantially more computation, particularly when they involve repeated model fitting, bootstrap procedures, or null calibration.

The following table reports available recorded runtimes.

| Study | Recorded runtime | Approximate duration |
|---|---:|---:|
| Main localization study | 347.3 seconds | 5.79 minutes |
| Localized GOF comparisons (Experiment B) | 1,250.041 seconds | 20.83 minutes |
| Dimension and orientation, main phase | 271.555 seconds | 4.53 minutes |
| Contiguous alternatives | 2,741.094 seconds | 45.68 minutes |
| Monte Carlo sample-size sensitivity | 1,208.605 seconds | 20.14 minutes |
| Gaussian mixture candidate-range sensitivity (Experiment A) | 81,111.708 seconds | 22.53 hours |

The global GOF, global comparison, and tree-sensitivity directories contain additional run-specific timing information.

The durations above describe the recorded runs or computational phases. They should not necessarily be interpreted as the total time required to repeat every component of an experiment, including calibration, preprocessing, summarization, and figure generation.

In particular, the Monte Carlo sample-size sensitivity runtime describes the recorded invocation rather than a verified complete historical wall-clock duration.

Actual runtimes depend on:

- Sample size and dimension.
- Number of simulation replicates.
- Number of competing procedures.
- Monte Carlo sample size.
- Bootstrap and calibration settings.
- Model-fitting and numerical integration costs.
- Hardware and parallelization.

For readers interested primarily in verifying the numerical results, reproduction from saved results is recommended over repeating the complete simulations.

See the [Reproduction Guide](REPRODUCTION_INDEX.md) for the corresponding commands.

## Illustrative examples and applications

The Gaussian illustrative example and insurance application have dedicated reproduction scripts.

The following computational environment was used to regenerate these examples:

| Item | Recorded setting |
|---|---|
| R version | 4.5.3 (2026-03-11 ucrt) |
| Platform | Windows, 64-bit |
| `mvtnorm` | 1.5.0 |
| `copula` | 1.1-7 |
| `gsl` | 2.1-9 |
| `ggplot2` | 4.0.5 |

These versions describe the environment used for the documented reproduction of the examples. The complete historical environment of the original examples is not available.

### Gaussian goodness-of-fit illustration

The Gaussian example uses:

- Sample size: 1,500.
- Significance level: 0.10.
- Null replicates: 1,000.
- Alternative replicates: 1,000.
- Original replicate-indexed random seeds.
- Random seed 5 for the illustrative figures.

The recorded runtime for the 2,000 simulation replicates was approximately 267.56 seconds (4.46 minutes).

The reproduced empirical rejection probabilities are:

| Quantity | Estimate | Monte Carlo standard error |
|---|---:|---:|
| Type-I error | 0.069 | 0.008015 |
| Power | 0.937 | 0.007683 |

These correspond to the values reported in the paper after rounding.

### Insurance-data copula application

The application uses the `loss` dataset available through the R package `copula`.

After applying the uncensored-observation filter, the analysis contains 1,466 observations.

The data are transformed into pseudo-observations using ranks divided by the sample size plus one.

The application evaluates the Clayton, Frank, and Gumbel–Hougaard copula models.

The recorded computation time for the three GOF scores was approximately 0.19 seconds.

The original application script does not specify a random seed. The reproduced probability calculations are deterministic and do not require randomized numerical integration.

### Gaussian mixture illustration

The original representative sample and plotting inputs for the overlapping Gaussian mixture illustration are unavailable.

A dedicated script generates a representative equivalent illustration using a documented new random seed.

This illustration should be distinguished from an exact reproduction of the original figure or a repetition of the original mixture recovery experiment.

Detailed reproduction settings and commands for these examples are available in the [Examples and Applications Reproduction Notes](APPLICATION_REPRODUCTION.md).

## Parallel computation

Several simulation studies use parallel execution to reduce computational time.

The recorded worker counts are:

| Study | Number of workers |
|---|---:|
| Global GOF comparisons | 6 |
| Localized comparisons (Experiment B) | 10 |
| Dimension and orientation, main phase | 8 |
| Contiguous alternatives | 6 |

Worker counts for other experiments are available where recorded in their corresponding metadata.

For Experiment B, the recorded computing environment includes:

| Hardware or system property | Recorded value |
|---|---|
| Operating system | Windows 11 x64, build 26300 |
| Processor identifier | Intel64 Family 6 Model 186 Stepping 3 |
| Physical cores | 10 |
| Logical processors | 12 |
| Parallel workers | 10 |

These specifications describe the recorded experimental environment and are not minimum hardware requirements.

Users may adjust the number of workers according to their computing resources, provided that the experiment's random number generation and pairing conventions are preserved.

## Recording your computational environment

When repeating the experiments or applying the methodology to new datasets, we recommend recording the software environment and random number settings.

The following R commands provide useful information:

```r
R.version.string
sessionInfo()
RNGkind()
Sys.info()
parallel::detectCores()
```

To inspect the versions of relevant installed packages:

```r
packages <- c(
  "mvtnorm",
  "steinsampling",
  "MASS",
  "copula",
  "gsl",
  "ggplot2"
)

installed <- vapply(
  packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)

sapply(packages[installed], function(pkg) {
  as.character(packageVersion(pkg))
})
```

Session information and random number settings can also be saved to a text file:

```r
capture.output(
  sessionInfo(),
  RNGkind(),
  Sys.info(),
  file = "computational_environment.txt"
)
```

For simulation experiments, it is useful to record:

- The complete experiment configuration.
- Initial and experiment-specific random seeds.
- R and package versions.
- Numerical integration settings.
- Parallel worker counts.
- Calibration and bootstrap settings.
- Start time, end time, and elapsed runtime.

These records facilitate comparison between runs performed in different computational environments.

## Reproducibility considerations

The repository preserves the available experiment configurations, simulation seeds, saved numerical results, calibration inputs, and computational metadata.

However, the completeness of the historical records varies by experiment.

In particular:

- A complete historical RNG-state archive and repository-wide `RNGkind()` specification are unavailable.
- Package versions are not recorded consistently for every original experiment.
- Numerical integration algorithms and tolerances are not pinned in a common configuration file.
- Historical hardware, memory, worker counts, and total wall-clock runtimes are not consistently recorded.
- The complete historical software environment for the original illustrative examples and applications is unavailable.

Consequently, rerunning the simulation studies under different software versions or computational environments may produce small numerical differences.

The recorded package versions should be treated as experiment-specific information rather than a complete historical dependency lockfile.

Reproduction from saved numerical results avoids many of these difficulties because it uses the original saved outputs rather than generating new simulation datasets or repeating model fits.

The [Reproduction Guide](REPRODUCTION_INDEX.md) distinguishes reproduction from saved results, regeneration using original code and seeds, application reproduction, representative equivalent illustrations, and full simulation regeneration.

## Further resources

- [Repository README](../README.md): overview and quick-start instructions.
- [User Guide](USER_GUIDE.md): detailed documentation of the reusable implementation.
- [Reproduction Guide](REPRODUCTION_INDEX.md): experiment-specific reproduction commands.
- [Experiment Manifest](experiment_manifest.csv): structured inventory of experiment configurations and result sources.
- [Examples and Applications Reproduction Notes](APPLICATION_REPRODUCTION.md): additional computational settings for the illustrative examples and applications.
- [Paper](https://arxiv.org/abs/2606.29021): theoretical development and numerical studies.
