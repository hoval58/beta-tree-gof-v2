# Gaussian-mixture candidate-range sensitivity

- Phase: `final_B1000`; 1000 requested replicates per mixture setting.
- Original datasets use seeds equal to replicate numbers. Mixtures, sample sizes, alpha=0.1, weighted-Bonferroni Beta-tree construction, and k-means `nstart=25` are unchanged.
- Candidate fits and GOF scores are computed once per dataset and reused for all four selection ranges. Candidates 2 onward retain the original RNG order; the one-component score is evaluated afterward so it cannot perturb the baseline fits.
- Candidates are evaluated only until the first score of 1, except that evaluation continues as needed through 15 when no earlier candidate passes.
- Runtime: 81111.7 seconds (22.53 hours).

## Results

Baseline recovery was 0.972 for the well-separated setting and 0.988 for the overlapping setting (reported manuscript values: 0.972 and 0.988, respectively).
Across nonbaseline ranges, the largest paired proportion changing the selected component count was 0.014.
See `summary_results.csv` for exact binomial intervals and all requested diagnostics.

## Validation and computational notes

- Matched-seed cached baseline scores reproduced the literal original early-stopping implementation in every checked pilot replicate.
- The one-component analytic fit agrees with `kmeans(..., centers=1)` in mean, covariance, and unit weight to numerical tolerance; it is computed without consuming k-means initialization randomness.
- The 3D rectangle probabilities use `mvtnorm::pmvnorm`, as in the original code. Its default 3D integration consumes RNG, which is why preserving candidate order is essential.
- The committed original script stores `cpt_1` (frequency of any score 1) as `successes_distinct`, rather than the recovery counter; the new files report recovery and score-1 selection separately.
- No prior replicate-level mixture results were found in the repository, so there were no saved candidate fits to reuse. Existing experiments and results were not modified.
