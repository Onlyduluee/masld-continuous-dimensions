# Continuous Clinical Dimensions of MASLD

**Interactive web atlas:** https://onlyduluee.github.io/masld-continuous-dimensions/

Client-side interactive companion and minimal reproducible R code for *Continuous clinical dimensions of MASLD and their associations with liver stiffness and cardiovascular outcomes: a multi-cohort study*.

## Contents
- `analysis.R` — Minimal R script for 2D DDRTree derivation, frozen aggregate-parameter projection, mutually adjusted cohort models and jackknife paired directional tests.
- `index.html` — Self-contained interactive viewer (150-node phenotype atlas, frozen GAM projection sandbox and cross-cohort liver/cardiac summaries).
- `aggregate_atlas_data.json` — Exported aggregate parameters and cohort summary tables only (no individual-level participant records).
- `.nojekyll`, `LICENSE` (MIT).

## Quick projection example in R
```r
source("analysis.R")
sample_profile <- data.frame(
  age = 46, female = 0, bmi = 29.0, tg = 3.10, alt = 96, hdl = 1.10,
  glu = 5.80, ldl = 3.40, ggt = 118, plt = 225, ast = 54, dbp = 74, sbp = 118
)
project_from_atlas(sample_profile)
```

## Notes
- Runs entirely from aggregate parameters with no individual-level Chinese participant records included.
- For research and visual exploration only; not a clinical diagnostic or individual risk-prediction tool.