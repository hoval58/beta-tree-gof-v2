# Gaussian-mixture candidate-range sensitivity

This experiment preserves the two generators and Beta-tree/k-means settings in
`mixture_example.R`, while reusing each candidate-specific fit and GOF score for
the four candidate ranges in the revision request.

Run the validated pilot first:

```powershell
Rscript simulations/mixture_candidate_sensitivity/run_mixture_candidate_sensitivity.R --phase=pilot_B50 --replicates=50 --validate-legacy=true
Rscript simulations/mixture_candidate_sensitivity/validate_mixture_candidate_sensitivity.R pilot_B50
```

After the pilot passes, run the full experiment:

```powershell
Rscript simulations/mixture_candidate_sensitivity/run_mixture_candidate_sensitivity.R --phase=final_B1000 --replicates=1000 --validate-legacy=false
Rscript simulations/mixture_candidate_sensitivity/validate_mixture_candidate_sensitivity.R final_B1000
```

Each run checkpoints every five datasets and resumes from
`results/mixture_candidate_sensitivity/<phase>/checkpoint.rds`. CSV, LaTeX,
Markdown, validation, metadata, progress, and runtime outputs remain separate
from every existing experiment.
