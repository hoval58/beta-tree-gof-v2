# Beta-trees for multivariate goodness-of-fit

Code and saved simulation outputs accompanying the manuscript **â€œBeta-trees for testing multivariate goodness-of-fit and localizing deviations from a modelâ€** by ValÃ©rie N. P. Ho and Guenther Walther, prepared for submission to the *Journal of Multivariate Analysis*.

## What the method does

A Beta-tree recursively partitions a multivariate sample space into axis-aligned rectangles. The procedure compares each rectangle's probability under a specified null model with simultaneous Beta confidence intervals derived from the observed data. It returns a global goodness-of-fit (GOF) score and rejection decision, as well as significant and minimal significant rectangles that help localize departures.

The finite-sample type-I error guarantee applies to a **fixed, fully specified continuous null distribution**, subject to the assumptions in the manuscript. A model fitted to the same observations, including mixture and copula examples, is an empirical model-selection or diagnostic application; the fixed-null guarantee does not automatically apply.

## Quick start

Use R 4.0 or later. From the repository root, load the source interface:

```r
source("R/load_beta_tree.R")
```

The reusable interface uses base R. `mvtnorm` is needed for the included multivariate Normal and Gaussian mixture probability helpers and the mixture-selection procedure. The loader does not install packages.

### Exact probability under a fully specified Gaussian null

```r
set.seed(20261220)
X <- cbind(rnorm(250), rnorm(250))
normal_rectangle <- function(lower, upper) {
  prod(pnorm(upper) - pnorm(lower))
}
fit <- beta_tree_gof_fit(X, normal_rectangle, alpha = 0.05)
fit$score
fit$reject
fit$minimal_significant_rectangles
```

`X` is an `n` by `d` numeric matrix or data frame. The callback receives numeric `lower` and `upper` vectors of length `d`, including `-Inf` and `Inf` for unbounded sides, and must return one probability in `[0,1]`. See [docs/USER_GUIDE.md](docs/USER_GUIDE.md) for callback validation, tree and multiplicity settings, result fields, and boundary conventions.

### Monte Carlo null probabilities

```r
set.seed(20261221)
X <- matrix(rnorm(2 * 250), ncol = 2)
normal_sampler <- function(n) matrix(rnorm(2 * n), ncol = 2)
fit_mc <- beta_tree_gof_mc_fit(
  X, sampler = normal_sampler, m = 2000, alpha = 0.05, seed = 8128
)
fit_mc$score
fit_mc$reject
fit_mc$monte_carlo
```

The Monte Carlo sample must contain independent draws from the fixed null and must be independent of `X`. The public Monte Carlo interface uses the corrected family allocation: `alpha/2` for Beta-tree intervals and `alpha/2` for Clopper-Pearson intervals.

### Significant regions and plotting

`fit$significant_rectangles` contains every incompatible rectangle;
`fit$minimal_significant_rectangles` removes duplicates and significant
ancestors that contain smaller significant rectangles. For two-dimensional
fits, `plot_beta_tree_rectangles(fit, X, xlim=c(0,1), ylim=c(0,1))` plots the
minimal regions. Clipping is explicit; arbitrary input data are never silently
clipped to the unit square. Localization area and metric helpers are described
in the user guide.

### Gaussian mixture selection

```r
selection <- beta_tree_mixture_select(
  X, candidates = 2:10, alpha = 0.10, true_components = NULL
)
selection$selected_components
selection$achieved_score_one
selection$candidate_scores
```

Candidates are evaluated in increasing order and stop at the first GOF score
of one; if none achieves one, the smallest candidate attaining the maximum
evaluated score is selected. Scores after early stopping are not fabricated.
Recovery of a known true component count is separate from attaining score one.
Three-dimensional `mvtnorm::pmvnorm` calls may consume random numbers, so
including candidate 1 can affect subsequent RNG state. Experiment A uses a
separate, documented caching/evaluation scheme to preserve its paired baseline
RNG sequence.

## Installation and dependencies

For core exact GOF with a user-supplied probability callback, no non-base R
package is required. Install `mvtnorm` for Gaussian rectangle probabilities
and mixture selection:

```r
install.packages("mvtnorm")
```

The expanded simulation comparisons have additional dependencies. In
particular, the KSD comparison uses `steinsampling`; the historical runs used
version 0.1.2. The package is available from CRAN, but a current installation
may be newer than the historical version. For exact historical comparison,
install the archived 0.1.2 release from CRAN's archive and verify
`packageVersion("steinsampling")`. Other experiment-specific scripts may use
`copula`, `gsl`, `MASS`, and plotting/base packages; consult each experiment
README and [docs/COMPUTATIONAL_METADATA.md](docs/COMPUTATIONAL_METADATA.md).
The repository-local `.r-library` is not required for public use and should
not be copied as a dependency installation.

The package versions recorded with historical runs are not a complete
repository-wide lockfile. Do not treat the current machine's installed package
versions as the historical environment. No packages are installed by the
loader or reproduction utilities.

## Repository map

- `R/`: reusable Beta-tree implementation and source entry point.
- `examples/`: five small standalone examples.
- `tests/`: inexpensive unit and regression checks.
- `simulations/`, `simulation_*`: experiment-specific runners, utilities, and
  validation code. Some legacy scripts execute work when sourced; inspect them
  before running.
- `results/`: raw data, summaries, calibration inputs, and checkpoints.
- `figures/`: existing experiment figures.
- `scripts/`: Stage 4 saved-result validation and reproduction entry points.
- `docs/`: user guide, experiment index, manifest, and computing metadata.
- `validation/`: saved-result validation reports and Stage 4 checks.

## Tests and reproduction

From the repository root, the quick checks are:

```text
Rscript tests/run_tests.R
```

The base-R suite covers tree construction, probability callbacks, confidence
intervals, multiplicity, rejection, localization, Monte Carlo allocation,
mixture selection, input validation, and fixed-case legacy regression checks.
It does not prove the theoretical guarantee or independently rerun the
simulation study.

For saved-result reproduction, see [docs/REPRODUCTION_INDEX.md](docs/REPRODUCTION_INDEX.md).
The Stage 4 commands read saved results and write new run-labelled outputs:

```text
Rscript scripts/validate_saved_results.R
Rscript scripts/reproduce_tables.R reproduced_results/stage4/<validation-run>
Rscript scripts/reproduce_figures.R reproduced_results/stage4/<validation-run>
```

The currently implemented Stage 4 utilities cover a subset of tables and
figures; the index identifies results that need manuscript-specific inputs or
an application run. They do not launch simulation runners. Full experiments
must be selected and run individually using their experiment documentation;
there is no all-experiments launch command. Stage 4 did not rerun simulations.

## Computational requirements

Quick examples and tests complete in seconds on the recorded environment.
Expensive runs vary considerably: the candidate-range mixture sensitivity
experiment took about 22.53 hours; competing-procedure experiments use saved
null calibrations and KSD bootstrap calculations. Per-experiment worker counts,
calibration settings, runtimes, and missing historical metadata are listed in
the computational metadata and experiment manifest. Do not run full runners
when the goal is only to regenerate saved-result tables or figures.

## Citation and attribution

Please cite the manuscript using its final publication details once available.
Do not infer acceptance, publication, or DOI status from this working
repository. The original Beta-tree implementation builds on code by
[Qian Zhao](https://github.com/zq00/BetaTree); preserve that attribution.
Third-party packages retain their own licenses. The proposed software license and remaining provenance/authority questions are summarized in the License section below and in NOTICE.

## Stage 5C original examples and application

The original Gaussian illustration was reproduced with its indexed seeds:
1,000 Type-I replicates and 1,000 power replicates at n=1500 and alpha=0.10.
The resulting rates were 0.069 (MCSE 0.008015) and 0.937 (MCSE 0.007683),
matching the manuscript's 0.07 and 0.94 after rounding. Run
`Rscript scripts/reproduce_original_toy_example_stage5c.R reproduced_results/stage5c/gaussian_example_rerun`
to write replicate and summary CSV files to a fresh directory.

The same seed-5 plotting block can be regenerated with
`Rscript scripts/reproduce_original_toy_figures_stage5c.R reproduced_results/stage5c/gaussian_figures_rerun`.
Insurance
Table 4 scores and Figure 5 are reproduced with:

```text
Rscript scripts/reproduce_insurance_application_stage5c.R reproduced_results/stage5c/insurance_application_rerun
```

This command uses `copula::loss`, applies the original uncensored-row filter
and rank/(n+1) transform, and writes scores, metadata, minimal rectangles,
and Figure 5 PNG/PDF to that new directory. It computes Clayton 0.9212598,
Frank 0.9842520, and Gumbel-Hougaard 1.0, matching the displayed table after
rounding. The original script contains no seed; the probability calculations
are deterministic. Stage 5C package setup and the limits on Figure 4 are
documented in [docs/STAGE5C_REPRODUCTION.md](docs/STAGE5C_REPRODUCTION.md).

For Figure 4, the repository did not contain the original representative
sample or plotting inputs. A separately labeled equivalent k=2/k=3 illustration
from one newly seeded overlap dataset is available with
`Rscript scripts/reproduce_representative_mixture_figure_stage5c.R reproduced_results/stage5c/mixture_figure_equivalent_rerun`; it is not
an exact reproduction and does not rerun the mixture recovery study.

The expanded simulation studies, mixture recovery experiment, and Experiment
A were not rerun. The Stage 5C outputs reproduce two original examples and do
not establish independent reproduction of the complete simulation study.


## License

The software source in this repository is proposed for release under the GNU Affero General Public License, version 3 only (AGPL-3.0-only); see [LICENSE](LICENSE) and [NOTICE](NOTICE). The reusable implementation is based in part on the BetaTree R implementation by Qian Zhao. The authors have confirmed the redistribution rights and authority for this release. The exact upstream revision used locally remains undocumented. The manuscript, saved numerical results, figures, and third-party data are not automatically licensed by the software license; review their applicable terms separately. Third-party dependencies retain their own licenses.



