# MASLD Continuous Phenotype Atlas & Projection Explorer

**Live interactive web atlas:** https://onlyduluee.github.io/masld-continuous-dimensions/

Standalone client-side web companion for the manuscript:

> **Continuous clinical dimensions of MASLD: divergent liver stiffness and overlapping cardiac risk**  
> *(Submitted as Original Research to eGastroenterology)*

---

## What this interactive companion provides

1. **Interactive Phenotype Atlas (150-node DDRTree map)**  
   Explore the continuous two-dimensional MASLD clinical space derived without outcomes in 41,019 Chinese adults (aged 20–72 years) and mapped onto two mutually adjusted clinical dimensions:
   - **H (liver enzyme dimension):** ALT, AST, GGT, triglycerides
   - **C (blood pressure dimension):** SBP, DBP, platelets  
   Toggle between terminal tree branches and 11 routine clinical overlays, click any of the 150 tree nodes to inspect 250-neighbour aggregate medians, and compare 11-variable China-to-US correlation transfer (`r = 0.987` for H; `r = 0.981` for C).

2. **Frozen Projection Sandbox (China → External Profiles)**  
   Enter 11 routine clinical inputs plus age and sex (supporting both **SI** and **US** unit presets) to compute exact frozen Chinese-SD coordinates (`H`, `C`), check out-of-range extrapolation flags, locate the projected point on the reference map, and view real-time additive contributions from each variable along H and C.

3. **Cross-Cohort Evidence Explorer**  
   Interactive view of the main cross-cohort evidence across:
   - **US NHANES (2017–2023, n = 1,773):** liver stiffness (LSM) before and after BMI + CAP adjustment (H persists at +7.1%, LSM ≥8 kPa OR 1.69; C attenuates to +0.1%, OR 0.97)
   - **US NHANES III (n = 1,217; mortality linkage n = 1,216, median 25.83-year follow-up):** ultrasound hepatic steatosis (`H/C = 2.30`), heart disease mortality (138 deaths; HR `1.33` vs `1.36`, `H/C = 0.98`), all-cause mortality (495 deaths; HR `1.16` vs `1.33`), and mutually adjusted spline curves
   - **Formal paired liver-vs-cardiac and intersection–union directional tests**

---

## Repository contents

| File | Description |
| :--- | :--- |
| `index.html` | Self-contained, offline-ready single-page web application (~660 KB; zero external scripts, fonts or tracking). |
| `aggregate_atlas_data.json` | Exported aggregate model parameters and summary tables used by `index.html` (empirical value-count lookup tables, linear age/sex adjustment coefficients, 1D GAM spline evaluation grids, 150-node 250-neighbour aggregate medians and archived cohort effect estimates). |
| `.nojekyll` | Instructs GitHub Pages to serve static assets directly without Jekyll preprocessing. |
| `LICENSE` | MIT License. |

---

## Data governance & verification

- **Zero individual-level Chinese records:** Institutional governance prohibits redistribution of individual-level Chinese health examination records. Both `index.html` and `aggregate_atlas_data.json` contain **only aggregate parameters and summary statistics**.
- **Exact numerical parity:** The browser JavaScript projection (`projectProfile`) was verified against the frozen R `project_china()` model across synthetic validation profiles spanning interior, boundary and out-of-range inputs (`max |ΔH| < 0.0001 SD`, `max |ΔC| < 0.0001 SD`, 100% exact out-of-range flag match).
- **Local offline use:** You can download `index.html` and open it directly in any modern browser with no internet connection or local server required.

---

## Intended use

This web application is provided for **research phenotyping, peer review and visual exploration only**. It is not a clinical diagnostic, staging or individual risk-prediction tool.
