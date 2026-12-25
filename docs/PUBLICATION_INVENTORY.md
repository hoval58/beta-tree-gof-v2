# Proposed public-release file inventory

This is a proposal only. No file was moved, deleted, staged, uploaded, or
added to Git LFS during Stage 5. Repository licensing is unresolved, so this
inventory does not authorize public release.

## Proposed classifications

| Class | Files to consider | Recommendation |
|---|---|---|
| A. Reusable source | `R/`, core-facing examples, public documentation | Include after author review and license decision. |
| B. Simulation source | `simulations/`, `simulation_*`, non-launching helpers, experiment READMEs | Include the exact source/configuration and preserve paths; clearly label historical and corrected variants. |
| C. Documentation/tests | `README.md`, `docs/`, `tests/`, `examples/` | Include after the remaining Stage 5 audit and dependency review. |
| D. Authoritative final results | Final replicate-level CSV/RDS files and final summaries for manuscript experiments | Preserve the raw inputs needed by Level 2 reproduction; large files may be placed in a versioned archive with checksums and stable identifiers. |
| E. Calibration inputs | Final M=9,999 null calibration distributions for competing tests | Essential for exact saved-result reproduction of calibrated competitors; archive externally if repo limits require it. |
| F. Publication figures/summaries | Final figures and formatted manuscript summaries | Include source summaries and scripts; generated figures can be retained as convenient artifacts. |
| G. Pilot/historical | Pilot, smoke, development, superseded Monte Carlo outputs | Optional historical archive, not mixed with authoritative results. Keep provenance metadata if retained. |
| H. Checkpoints | Per-replicate checkpoints, run state, resume records | Useful for restart provenance but not necessary if final outputs are complete; prefer separate archive if size constrained. |
| I. Local package libraries | `.r-library/`, `simulations/gof_comparison/library/` built package payload | Do not publish built libraries/binaries as source. Document package versions and installation instead. |
| J. Machine-specific | `.Rhistory`, `.RData`, absolute-path logs, temporary HTML/cache outputs | Exclude unless specifically reviewed and converted to portable documentation. |
| K. Private files | Manuscript review folder, backups, user-specific audit snapshots, personal paths | Keep outside the public repository. Never copy or publish. |

## Large-file snapshot

The Stage 4 file inventory recorded approximately 198 MiB total: about 166 MiB
raw/replicate results, 12 MiB checkpoints/state, and 8 MiB figures. The largest
individual entries in that inventory included:

| Relative path | Bytes | Proposed handling |
|---|---:|---|
| `results/gof_comparison/raw/final_B1000/gof_comparison_raw_final_B1000.csv` | 89,202,179 | Essential raw result; consider versioned archive if Git hosting limits are a concern. |
| `simulation_contiguous_alternatives/results/raw/final_B1000/contiguous_raw_final_B1000.csv` | 14,159,720 | Essential raw result; archive option. |
| `results/tree_sensitivity/raw/final_B1000/tree_sensitivity_raw_final_B1000.csv` | 11,956,195 | Essential raw result; archive option. |
| `results/global_gof/raw/final_B1000/global_gof_raw_final_B1000.csv` | 9,097,142 | Essential raw result; archive option. |
| `simulation_localized_comparison/results/raw/final_B1000/localized_comparison_raw_final_B1000.csv` | 8,520,671 | Essential Experiment B raw result; archive option. |
| `results/dimension_orientation/raw/final_main_B1000/dimension_orientation_raw_final_main_B1000.csv` | 8,197,189 | Essential raw result; archive option. |
| `results/gof_comparison/raw/final_B1000/gof_comparison_raw_final_B1000.rds` | 3,263,336 | Duplicate-format raw result; determine whether both CSV/RDS are required. |
| `results/localized_alternatives/raw/final_B1000/localized_raw_final_B1000.csv` | 3,114,647 | Essential raw result; archive option. |
| `results/mixture_candidate_sensitivity/final_B1000/candidate_scores.csv` | 2,739,467 | Essential cached scores for validating Experiment A without refits. |
| `results/localized_alternatives/raw/local_sqrt_n_B1000/localized_raw_local_sqrt_n_B1000.csv` | 2,320,826 | Essential if the shrinking-alternative supplement table is retained. |
| `results/dimension_orientation/raw/final_permutation_B1000/dimension_orientation_raw_final_permutation_B1000.csv` | 2,161,043 | Essential for the paired permutation table. |
| `simulation_mc_sensitivity_corrected_alpha/results/checkpoint_full_B1000.csv` | 2,125,595 | Checkpoint is optional for reproduction once final replicate results are present. |
| `simulation_mc_sensitivity_corrected_alpha/results/replicate_results_full_B1000.csv` | 2,125,595 | Essential authoritative corrected Monte Carlo raw result. |
| `results/localized_alternatives/raw/region_size_B200/localized_raw_region_size_B200.csv` | 1,926,632 | Essential for the 200-replicate region-size table. |

Sizes come from `validation/stage4/file_size_inventory_final.csv` and are a
Stage 4 snapshot, not a fresh post-Stage-5 size scan. The inventory includes
duplicate CSV/RDS representations and historical/pilot material; authors
should decide whether all formats are needed before release.

## Suggested `.gitignore` review

The current pattern `*.pdf` would also ignore legitimate publication figures.
Before a future release, consider replacing broad generated-file exclusions
with explicit patterns for temporary PDFs/caches and explicitly allowing
selected `figures/**` publication artifacts. Also review `.Rhistory`, `.RData`,
local library paths, absolute paths, and machine-specific outputs. No
`.gitignore` change was made during this stage.

## Archive and size policy

Keep small source, configuration, tests, documentation, compact summaries,
and checksums in Git. For bulky raw data or calibration inputs, consider a
versioned external research archive if the host's limits make Git impractical.
Use Git LFS only if the authors choose to manage the repository's long-term
large-file storage and migration. No archive or LFS configuration was created.
