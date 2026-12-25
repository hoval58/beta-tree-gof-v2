# Computational metadata inventory

This document separates historical metadata recorded with completed runs from
the current Stage 4 validation environment. It does not infer a historical
setting from the current machine.

## Historical run metadata found

| Study | Recorded environment/settings | Recorded runtime |
|---|---|---:|
| Global GOF | R 4.5.3; saved session file. Per-replicate dataset seeds are deterministic by family/effect/sample size/replicate; alpha is not in the seed so alpha rows share data. | Final runtime available in saved run metadata; see `results/global_gof/raw/final_B1000/`. |
| GOF competitors | R 4.5.3; `steinsampling` 0.1.2; final calibration M=9,999 per sample size; 64 Projection-CvM directions; 1,000 KSD bootstrap replicates; six workers recorded. | Run/calibration metadata in `results/gof_comparison/`; some total timings are stored by run. |
| Localized main | R 4.5.3; `steinsampling` 0.1.2; existing final calibration M=9,999; KSD bootstrap=1,000; ten workers; seed/fingerprint rows saved. | 347.3 seconds in the prior audit metadata. |
| Experiment B | R 4.5.3, Windows 11 x64 build 26300; Intel64 Family 6 Model 186 Stepping 3; 12 logical and 10 physical cores; ten workers; calibration M=9,999; KSD bootstrap=1,000. | 1,250.041 seconds. |
| Dimension/orientation | R 4.5.3; Windows session records exist by sub-run; main phase records eight workers. | Main phase 271.555 seconds; phase metadata under `results/dimension_orientation/raw/`. |
| Tree sensitivity | R 4.5.3 session info saved; B=1,000; alpha=.05. | `results/tree_sensitivity/raw/final_B1000/` metadata. |
| Contiguous alternatives | R 4.5.3, Windows 11 x64 build 26300; six workers; 1,000 KSD bootstraps; alpha=.05; final calibration M=9,999. Seeds are defined in `simulation_contiguous_alternatives/scripts/contiguous_utils.R`; c=0 reuses prior null rows. | 2,741.094 seconds. |
| Corrected Monte Carlo | R 4.5.3; `mvtnorm` package not required by this computation; n=2,000, alpha=.10 split into .05/.05; data seed=replicate, MC base seed=100000+replicate, extension seed formula in `corrected_alpha_utils.R`. | 1,208.605 seconds for recorded invocation; this is not necessarily a full historical wall time. |
| Experiment A | `mvtnorm` 1.5.0 and `MASS` 7.3.65 recorded; replicate-number dataset seeds; k-means nstart=25; RNG-sensitive candidate caching documented. Worker count not located. | 81,111.708 seconds (about 22.53 hours). |

Other saved information includes session text, per-run RDS metadata, calibration
labels/checksums, method-specific seeds, and checkpoint state. The precise
presence differs by experiment; consult each path in
[`experiment_manifest.csv`](experiment_manifest.csv).

## Current Stage 4 validation environment

* R version observed: 4.5.3 (2026-03-11 ucrt).
* Platform: x86_64-w64-mingw32/x64; Windows 11 x64 (build 26300 is present in
  saved session records; current command environment also reported this R
  build in the Stage 4 tests).
* Test framework: base R assertions; `testthat` unavailable.
* `.r-library` is added to `.libPaths()` by the test runner. The embedded
  project library `simulations/gof_comparison/library` contains
  `steinsampling` 0.1.2 for the comparison scripts.
* No package was installed or updated in Stage 4.

## Information not consistently recorded

There is no repository-wide `RNGkind()` declaration or complete RNG-state
archive. Package versions are missing for some historical runs. CPU, memory,
worker count and wall-time are not recorded consistently. Numerical integration
algorithm/tolerances are not pinned in a common metadata file. Historical
hardware and dependencies for the original illustrative, mixture, and
insurance examples cannot be recovered from their current source alone.

The current package library must not be presented as a historical lockfile.
The manuscript review sources now exist outside the repository. Their precise
source/PDF build correspondence and several experiment-specific historical
versions still need author-side review before promising exact environment
reproduction.

## Stage 5 dependency and review findings

The public reusable core calls base R and uses `mvtnorm` for multivariate
Normal rectangle probabilities and Gaussian mixture probability calculations.
The saved comparison experiment bundle contains `steinsampling` 0.1.2; its
historical installation is present under
`simulations/gof_comparison/library/steinsampling/`. The public CRAN release
has since advanced to 0.1.3, so reproducing historical KSD results should use
and verify archived 0.1.2. The CRAN package index lists the current release
and the archive lists 0.1.2: [CRAN steinsampling](https://cran.r-project.org/web/packages/steinsampling/index.html),
[CRAN archive](https://cran.r-project.org/src/contrib/Archive/steinsampling/).

The current Stage 5 test environment reports R 4.5.3 (2026-03-11 ucrt). The
test runner uses the repository-local `.r-library` when it is present, and
the experiment comparison code can use its embedded `steinsampling` library.
At this check, `mvtnorm`, `steinsampling`, `copula`, and `gsl` were not
available through default `.libPaths()`; the suite itself completed using its
configured project paths. No package installation was attempted.

The latest review-folder source files were dated 2026-12-21. The main PDF was
dated 11:36:24, while its TeX source was dated 11:37:26; the supplement PDF
was dated 11:37:15, while its TeX source was dated 11:37:35. The PDFs' page
object scan found 25 main pages and 14 supplement pages. Because each TeX
source is newer than its PDF, the PDF/source correspondence must be checked
before treating every table cell in the PDF as represented by the TeX source.

Historical omissions remain: complete RNG state and RNGkind settings for all
experiments, exact numerical integration controls across all runs, and
consistent CPU/memory data were not found. Stage 5C now has a separate saved
insurance application output bundle, but the original package versions and
RNG seed were not recorded. Do not infer the historical environment from
current installed versions.

## Stage 5C current reproduction environment

| Item | Stage 5C observation |
|---|---|
| R | 4.5.3 (2026-03-11 ucrt) |
| Platform | Windows x64; startup emitted locale-setting warnings |
| Isolated library | New user library outside the repository; machine-specific absolute path omitted |
| Added packages | `copula` 1.1-7, `gsl` 2.1-9, `ggplot2` 4.0.5 and runtime imports, installed as CRAN Windows binaries |
| Existing package reused | `mvtnorm` 1.5.0 from repository-local `.r-library` |
| Gaussian example | 2,000 replicates, about 267.56 seconds wall time; per-replicate elapsed times and seeds saved |
| Insurance application | 1,466 records; about 0.19 seconds for three GOF scores in the final run; no seed recorded in original code and no random integration used |
| Figure output | Seed-5 Gaussian panels and insurance Clayton panel written to new Stage 5C directories |

These versions and timings describe the current reproduction only, not the
historical published-results environment. The first attempted broad package
installation was stopped before installation; only runtime packages needed
for the application and figures were then installed. Package installations
were not made in the repository-local or default libraries. The Stage 5C
details and commands are in [`STAGE5C_REPRODUCTION.md`](STAGE5C_REPRODUCTION.md).
