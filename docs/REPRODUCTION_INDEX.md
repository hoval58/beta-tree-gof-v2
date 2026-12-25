# Reproduction index

This index maps the principal revised manuscript and supplementary results to
their existing local scripts and saved inputs. Current manuscript review
sources were found outside this repository at the author-provided review
location. Their LaTeX table labels were inspected during Stage 5. PDF and TeX
modification times differ, so the exact build correspondence remains to be
confirmed. Review files are private working materials and must not be copied
into a public release.

Paths below are relative to the repository root. “Final” refers to the saved
`final`/`final_B1000` result set indicated, not a claim that every simulation
has been rerun independently.

## Main manuscript

| Section/result | Runner and configuration | Authoritative saved results | Reproduction assets and status |
|---|---|---|---|
| 5.1 Gaussian example, Figures 1–2 | `toy_example.R`; settings are embedded in the script | No dedicated replicate bundle or clearly mapped final figure outputs found | `plotting_toy_example.R` contains plotting helpers. This legacy script runs 1,000 replicates when sourced; do not source it for a quick demo. Saved-result regeneration is unavailable. |
| 5.2 global GOF, Table 1 and Figures | `simulations/global_gof/run_simulations.R`, `simulations/global_gof` scripts/config; competitors separately in `simulations/gof_comparison/run_comparison.R` and `config.R` | Beta-tree: `results/global_gof/raw/final_B1000/global_gof_raw_final_B1000.rds` and `results/global_gof/summaries/final_B1000/`; comparison: `results/gof_comparison/raw/final_B1000/gof_comparison_raw_final_B1000.rds`, `results/gof_comparison/summaries/final_B1000/` | `simulations/gof_comparison/summarize_comparison.R`, `plot_comparison.R`, and `write_manuscript_summary.R`. Beta-tree output contains 102,000 method rows (17 alternatives × 3 n × 1,000 × 2 alpha); comparison contains 408,000 rows. Saved validators report no failures. `global_gof` is the Beta-tree source study; `gof_comparison` imports/reuses those Beta-tree results and adds competitors. |
| 5.2 contiguous alternatives | `simulation_contiguous_alternatives/scripts/run_contiguous_simulation.R`; settings in `scripts/contiguous_utils.R` | `simulation_contiguous_alternatives/results/raw/final_B1000/contiguous_raw_final_B1000.rds` and `results/summaries/final_B1000/` | `scripts/summarize_contiguous.R`, `plot_contiguous.R`, and `validate_contiguous_run.R`. Independent Stage 4 validation is in `validation/stage4/saved_results_validation_<run-id>.txt`; recalculated CSV/LaTeX are generated separately. |
| 5.3 localization, Table 2, Figure 3 | `simulations/localized_alternatives/run_localized_simulations.R`, `config.R` | `results/localized_alternatives/raw/final_B1000/localized_raw_final_B1000.rds`; `results/localized_alternatives/summaries/final_B1000/` | `summarize_localized_results.R`, `plot_localized_results.R`, `make_manuscript_summary.R`; validation is `results/localized_alternatives/validation/validation_results.txt`. Main grid: n=250,500,1000; 7 epsilon values; 1,000 each. |
| 5.3 region-size sensitivity | Same localized runner/config, separate saved B200 set | `results/localized_alternatives/raw/region_size_B200/` and `results/localized_alternatives/summaries/region_size_B200/` | `simulations/localized_alternatives/plot_sensitivity_results.R`; 200 replicates, not 1,000. Existing figures are under `figures/localized_alternatives/`. |
| 5.3 shrinking localized alternatives | Same localized runner/config, `local_sqrt_n_B1000` saved set | `results/localized_alternatives/raw/local_sqrt_n_B1000/` and `results/localized_alternatives/summaries/local_sqrt_n_B1000/` | `plot_sensitivity_results.R`; 1,000 replicates per configuration. |
| 5.3 Experiment B, localized global power | `simulation_localized_comparison/scripts/run_localized_comparison.R`; `localized_comparison_utils.R` and README specify settings | `simulation_localized_comparison/results/raw/final_B1000/localized_comparison_raw_final_B1000.rds`; `results/summaries/final_B1000/` | Existing validator/summarizer/plotter are in `simulation_localized_comparison/scripts/`. Audit validation reports exactly 7,000 datasets and 28,000 method rows, with no missing, duplicate, or failed method rows. Stage 4 regenerates power PDF/PNG from saved summaries under `reproduced_results/stage4/figures_<run-id>/`. |
| 5.4 dimension, orientation, ordering, rotations and permutations | `simulations/dimension_orientation/run_dimension_orientation.R`, `config.R` | `results/dimension_orientation/raw/final_{null,main,permutation,rotation}_B1000/`; combined result `results/dimension_orientation/summaries/final_B1000/combined_raw_final_B1000.rds` | Summarizer/plotter and saved validations are in `simulations/dimension_orientation/`; current saved validation reports 103,000 rows and zero failures. Final figure files are under `figures/dimension_orientation/final_B1000/`. |
| 5.4 tree construction sensitivity | `simulations/tree_sensitivity/run_tree_sensitivity.R`, `config.R` | `results/tree_sensitivity/raw/final_B1000/tree_sensitivity_raw_final_B1000.rds`; summaries under `results/tree_sensitivity/summaries/final_B1000/` | `summarize_tree_sensitivity.R`, `make_figures.R` and versioned validators/plotters in the same experiment directory. Existing final validation reports 69,000 rows, 69 configurations × 1,000, no failures, full-tree/leaf pairing and alpha allocation. |
| 5.5 corrected Monte Carlo, Table 3 | `simulation_mc_sensitivity_corrected_alpha/scripts/run_corrected_sensitivity.R`; configuration in `corrected_alpha_utils.R` | `simulation_mc_sensitivity_corrected_alpha/results/replicate_results_full_B1000.csv`; `aggregated_results_full_B1000.csv`; calibration-independent validation `validation_full_B1000.txt` | Table builder: `scripts/reproduce_tables.R` from Stage 4. Corrected result is authoritative. Earlier `simulation_mc_sensitivity/` is historical and must not be used for revised-paper reproduction. No MC sensitivity figure is specified. |
| 6.1 Gaussian mixture selection, Figure 4 | `mixture_example.R`; embedded experiment code | No authoritative final replicate-level selection bundle or saved Figure 4 input bundle was found | `mixture_example.R` is experiment code and can fit models when sourced. Do not source for saved-result reproduction. Experiment A below is a separate sensitivity study. |
| 6.2 insurance application, Table 4 and Figure 5 | `real_data_example.R` | No saved application outputs/session record/figure identified | Uses the `copula` package's `loss` data and evaluates Clayton, Frank and Gumbel-Hougaard models. It must be run as an application, not reproduced from saved result files; exact revised manuscript values need Stage 5 review. |

## Supplement

| Supplement section | Saved-result sources and commands |
|---|---|
| S1 competing procedures/global comparison | `results/gof_comparison/raw/final_B1000/`, `results/gof_comparison/calibration/final_M9999/`, `results/gof_comparison/summaries/final_B1000/`; summarize/plot/write scripts in `simulations/gof_comparison/`. Calibration is 9,999 per sample size. Contiguous tables and Figure S3 inputs are listed above. |
| S2 Experiment B, additional localization, region size, shrinking alternatives | `simulation_localized_comparison/` and `results/localized_alternatives/`; saved tables/figures and validators are identified in Section 5.3 rows above. |
| S3 dimension/orientation/ordering | `results/dimension_orientation/` and `figures/dimension_orientation/final_B1000/`; run/summarize/plot/validate scripts in `simulations/dimension_orientation/`. |
| S4 tree construction sensitivity | `results/tree_sensitivity/` and `figures/tree_sensitivity/final_B1000/`; scripts in `simulations/tree_sensitivity/`. |
| S5 corrected MC sample size sensitivity | Corrected MC paths above; Stage 4 table command produces CSV and LaTeX. |
| S6 Experiment A candidate-range sensitivity | `results/mixture_candidate_sensitivity/final_B1000/`; runner/cache utilities in `simulations/mixture_candidate_sensitivity/`. Final validation is now in `validation/stage4/`; no refitting is required for the saved-output checks. |

The requested S1–S16 table numbering cannot be confirmed without the current
manuscript and supplementary source files. Existing local table drafts and
captions are listed in the manifest and should be reconciled in Stage 5.

## Reproduction levels

### Level 1: quick demonstration

From the repository root, run `Rscript tests/run_tests.R` and source one of
`examples/01_exact_gaussian.R` through `examples/05_mixture_selection.R`.
These are small examples/tests and do not launch the research simulations.

### Level 2: saved-result reproduction

From the repository root:

```text
Rscript scripts/validate_saved_results.R
```

The command reports a new `reproduced_results/stage4/recalculated_<run-id>/`
directory and a matching report under `validation/stage4/`. Pass that reported
directory to:

```text
Rscript scripts/reproduce_tables.R reproduced_results/stage4/recalculated_<run-id>
Rscript scripts/reproduce_figures.R reproduced_results/stage4/recalculated_<run-id>
```

These commands create new run-labelled output directories, refuse to overwrite
existing files, and do not launch experiment runners. They regenerate the
corrected MC, contiguous and candidate-range tables, plus Experiment B and
contiguous power figures. Stage 5 added a safe global comparison figure
command, which reproduces the original plotting specification for alpha=.05
and .10 from saved comparison summaries:

```text
Rscript scripts/reproduce_global_gof_figures.R reproduced_results/stage5_global_gof_figures_<run-id> final_B1000
```

It emits both PDF and PNG and refuses to reuse an existing output directory.
The resulting alpha=.05 and alpha=.10 panels correspond to Supplement Figures
S1 and S2; exact visual
equivalence to manuscript artwork has not been established. Other original
figures remain in their experiment paths. The review-folder Figure 3/4/5
assets cannot be regenerated exactly from currently located saved inputs.

### Level 3: full simulation reproduction

Runner commands are documented in the experiment READMEs and scripts. They
are intentionally not combined into a master launch command. Before a full
run, select one experiment explicitly and inspect its runner arguments,
metadata and output-exists behavior. Exact reproduction remains limited where
historical RNG state, package versions, integration options, or hardware
details were not recorded. No full simulation was run in Stage 4.

## Result provenance cautions

* The earlier `simulation_mc_sensitivity/` results use an earlier alpha
  allocation. The corrected folder is authoritative for the revised paper.
* `null_type1_results_final.csv` comes from a distinct null study with its own
  seed scheme. Do not combine it with null rows in `results/global_gof/`,
  localized, dimension, tree, or corrected-MC studies.
* Contiguous `c=0` rows reuse 12,000 existing comparison-study null rows
  (three sample sizes × four methods × 1,000), and are not new independent
  null simulations.
* Experiment A final validations establish reconstruction from saved cached
  scores; the pilot legacy-equivalence evidence does not establish final
  legacy equivalence.
* The current supplement source has six sections, four figure environments,
  and 16 tables. Its table labels run from `tab:empirical_size_10` through
  `tab:candidate_sensitivity`, corresponding to S1–S16 in source order.
* Current review-folder PDFs predate their corresponding TeX files by about
  one minute. Confirm that these PDFs were built from the latest sources
  before using them as the final numerical authority.
* Stage 5 compared the main global type-I table, localized table, corrected
  Monte Carlo table, and candidate-range table against saved summaries. The
  exact illustrative example and insurance application still have no saved
  replicate/output bundles. Some tree/dimension table fields (runtime, node
  summaries, and paired-change metrics) require table-specific recalculation
  before their full cells can be called independently verified.

## Stage 5B table exports and current manuscript audit

The current working supplement source contains six sections and 16 tables,
labelled `tab:empirical_size_10`, `tab:precision_recall`, `tab:region_size`,
`tab:shrinking_local`, `tab:dimension`, `tab:orientation`, `tab:rotation`,
`tab:ordering`, `tab:permutation`, `tab:tree_complexity`,
`tab:tree_global_power`, `tab:tree_local_power`, `tab:tree_localization`,
`tab:tree_high_dimension`, `tab:mc_sensitivity`, and
`tab:candidate_sensitivity`. In source order these are S1–S16. Main Tables 1–3
have saved numerical sources. Main Table 4 (`tab:copula-scores`) has no saved
application output and is not generated.

From the repository root, create a new output directory and export the
supported tables as CSV (full precision from the saved source) and generic
LaTeX data tables:

```text
Rscript scripts/reproduce_stage5b_tables.R reproduced_results/stage5b_<run-name>
```

The utility does not launch simulation runners. It independently aggregates
saved raw dimension/orientation and tree-sensitivity records, checks those
aggregates against the existing summaries, and recalculates paired permutation
decision-change proportions. It refuses to overwrite an existing output
directory. The LaTeX files preserve the numerical data but are not exact
reproductions of the manuscript's layout or table-specific rounding. The
insurance table cannot be generated until saved application output exists.

The latest cell ledger is created with:

```text
Rscript scripts/audit_manuscript_table_tokens.R MAIN_TEX SUPPLEMENT_TEX OUTPUT_CSV
```

This ledger compares table number tokens with values in the relevant saved
source pools. It is a source-support cross-check; a nearest matching value is
not proof that a particular TeX row was joined to the exact same configuration
row. The detailed row-keyed audit and its evidence limitations belong in the
private manuscript review record, not in the public repository.

Figures S1 and S2 use saved global GOF summaries and can be recreated with
`scripts/reproduce_global_gof_figures.R` into a new output directory. Figures
S3 (contiguous alternatives) and S4 (Experiment B) are emitted by the Stage 4
figure reproduction utility from their saved summaries. These are equivalent
regenerations from the recorded plotting workflows; exact pixel-level
equivalence to the manuscript PDFs has not been established. Main Figures 1–2
lack their original saved replicate bundle, Figure 4 lacks its original
mixture plot inputs, and Figure 5 lacks saved insurance application outputs.
See the relevant legacy scripts and private Stage 5 audit for reproduction
requirements.

## Stage 5C update: original examples

The status rows above are superseded for the original Gaussian and insurance
examples by the completed Stage 5C work. The Gaussian illustration now has
saved replicate outputs and figure commands; the insurance table scores and
Clayton panel now have an application-specific reproduction command. See
[`STAGE5C_REPRODUCTION.md`](STAGE5C_REPRODUCTION.md) for exact settings,
numerical values, dependencies, and output paths. Figure 4's original inputs
and plot seed were not saved. A separate equivalent k=2/k=3 illustration is
generated by `Rscript scripts/reproduce_representative_mixture_figure_stage5c.R`;
it is not exact visual/data reproduction. No full simulation or
mixture-recovery experiment was rerun.
