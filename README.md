# FSSM: Fuzzy Subjective Structure Model

[![R Package](https://img.shields.io/badge/R%20Package-0.5.1-blue.svg)](https://github.com/MarekDejaUJ/FSSM) [![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0) [![Lifecycle: Experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

## Overview

**FSSM** (Fuzzy Subjective Structure Model) is an R package implementing a hybrid causal procedure designed for information behaviour research and social sciences. It bridges the gap between **structural equation modeling (SEM)** and **necessary condition analysis (NCA)** by introducing fuzzy logic and propensity score weighting.

FSSM allows researchers to answer questions that standard regression misses:

- *"Is X necessary for Y, or just helpful?"*
- *"Does X trigger Y deterministically, or just increase its probability?"*
- *"How does the causal effect change as X increases (Dose-Response)?"*
- *"Which respondents drive the typical-sufficiency claim? Which ones are necessity exceptions?"*

### Key Features

- **Dual Entry Routes:** Works with **PLS-SEM models** (via `seminr`) OR **Raw Data** (via entropy/MCDM weighting).
- **Causal Balancing:** Implements **Generalized Propensity Scores (GPS)** for continuous treatments and **Binary IPW** for threshold-based analysis.
- **Augmented cIPMA:** Extends the Importance-Performance Map with necessity bottlenecks and causal uplift.
- **Fuzzy Logic:** Formalizes four distinct causal claims (Typical/Probabilistic Sufficiency & Necessity).
- **Case-Level Output:** Per-respondent probabilities of sufficiency (`mu_S`) and necessity (`mu_N`) with practitioner recipes for slicing by claim.

## The Four Causal Claims

FSSM moves beyond simple "significance" to test four specific logical structures:

| Claim | Estimand | Threshold | Interpretation |
|---|:---:|:---:|---|
| **Typical Sufficiency** | $\alpha$ | $\tilde{\alpha} \ge 0.85$ | *"If X is high, Y is **typically** high."* (Consistency) |
| **Typical Necessity** | $\epsilon$ | $\tilde{\epsilon} \le 0.05$ | *"If Y is high, X is **rarely** low."* (Exception Rate) |
| **Probabilistic Sufficiency** | $\Delta$ | $\tilde{\Delta} \ge 0.15$ | *"Increasing X **raises the probability** of high Y."* (Causal Uplift) |
| **Probabilistic Necessity** | $\beta$ | $\tilde{\beta} \le 0.20$ | *"If X is low, high Y is **unlikely**."* (Constraint Strength) |

> **Note on ε vs β:** They are not redundant. ε measures necessity violations among high-Y cases (low `mu_N` where Y is observed). β measures Y prevalence among insufficient-X cases (`mu_¬S × mu_Y`). Necessity can hold (low ε) while sufficiency at T_X fails (high β) whenever Y is achievable without crossing T_X.

---

## Installation

```r
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")

# Stable release (core FSSM — main branch)
devtools::install_github("MarekDejaUJ/FSSM")

# CE branch — adds extended weighting methods, bootstrap CIs,
# positivity diagnostics, sensitivity analysis, and doubly robust estimation
devtools::install_github("MarekDejaUJ/FSSM@CE")

# Runtime dependencies (required for full functionality)
install.packages(c("seminr", "NCA", "patchwork"))

# Additional dependencies for CE branch features (install as needed)
install.packages(c("WeightIt", "cobalt", "survey", "quadprog"))
```

---

## Quick Start: The Two Routes

FSSM supports two workflows. Both produce an `fssm` object with identical downstream API.

### Route A: The PLS-SEM Route (Recommended)

Use this if you have a latent variable model defined in `seminr`. FSSM reads the model's outer weights and re-derives 0-100 composite scores using your theoretical scales.

```r
library(fssm)
library(seminr)

# 1. Load data
data("tam_data")

# 2. Define scales (theoretical min/max for EVERY indicator)
my_scales <- list(
  PU_01 = c(1, 5), PU_02 = c(1, 5), PU_03 = c(1, 5),
  CO_01 = c(1, 5), CO_02 = c(1, 5), CO_03 = c(1, 5),
  EOU_01 = c(1, 5), EOU_02 = c(1, 5), EOU_03 = c(1, 5),
  EMV_01 = c(1, 5), EMV_02 = c(1, 5), EMV_03 = c(1, 5),
  AD_01 = c(1, 5), AD_02 = c(1, 5), AD_03 = c(1, 5),
  USE_01 = c(1, 7)
)

# 3. Specify measurement + structural model (TAM-style, AI as mediator)
tam_mm <- constructs(
  composite("Perceived_Usefulness", multi_items("PU_0",  1:3)),
  composite("Compatibility",        multi_items("CO_0",  1:3)),
  composite("Ease_of_Use",          multi_items("EOU_0", 1:3)),
  composite("Emotional_Value",      multi_items("EMV_0", 1:3)),
  composite("Adoption_Intention",   multi_items("AD_0",  1:3)),
  composite("Technology_Use",       single_item("USE_01"))
)
tam_sm <- relationships(
  paths(from = c("Compatibility", "Perceived_Usefulness",
                 "Ease_of_Use", "Emotional_Value"),
        to   = "Adoption_Intention"),
  paths(from = c("Adoption_Intention", "Compatibility", "Perceived_Usefulness",
                 "Ease_of_Use", "Emotional_Value"),
        to   = "Technology_Use")
)

# 4. Estimate and bootstrap
tam_pls  <- estimate_pls(tam_data, tam_mm, tam_sm)
boot_tam <- bootstrap_model(tam_pls, nboot = 500, seed = 2026)

# 5. Run FSSM
result <- fssm(
  input            = boot_tam,
  target_construct = "Technology_Use",
  data             = tam_data,
  scales           = my_scales,
  target_level     = 85,
  confounders      = c("Age", "Gender"),  # set to NULL for uniform weights
  method           = "gps",              # or "binary", "ebal", "ipw", etc.
  pls_model        = tam_pls
)

# 6. View results
print(result)
summary(result)
```

### Route B: The Raw Data / Entropy Route

Use this if you don't have a PLS-SEM model and want to build composite scores directly from indicators using **Entropy Weighting** (Shannon's Entropy), which weights items by information content rather than loading strength.

```r
library(fssm)

# 1. Load data + same scales as Route A
data("tam_data")
my_scales <- list( /* same as above — every indicator */ )

# 2. Define syntax (lavaan style — every construct)
fssm_syntax <- "
  Perceived_Usefulness =~ PU_01 + PU_02 + PU_03;
  Compatibility        =~ CO_01 + CO_02 + CO_03;
  Ease_of_Use          =~ EOU_01 + EOU_02 + EOU_03;
  Emotional_Value      =~ EMV_01 + EMV_02 + EMV_03;
  Adoption_Intention   =~ AD_01 + AD_02 + AD_03;
  Technology_Use       =~ USE_01
"

# 3. Extract composites with entropy weighting
fssm_obj <- fssm_extract(
  input               = tam_data,
  syntax              = fssm_syntax,
  scales              = my_scales,
  indicator_weighting = "entropy"   # or "equal"
)

# 4. Run FSSM
result_raw <- fssm(
  input            = fssm_obj,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  method           = "gps"
)

print(result_raw)
```

---

## Reproducible test rig (A1–C2)

The package ships with an end-to-end integration runner that exercises both routes × indicator weightings × IPW methods across 10 configurations. Use it to validate an installation or to compare specifications side-by-side.

```bash
Rscript tests/integration/run_all.R
```

Output:

- `tests/integration/out/run_<timestamp>.log` — full console capture (print, summary, `check_fssm`, `check_assumptions_fssm`, `cases_fssm`, `case_summary_fssm`, `exceptions_fssm` for every config + side-by-side comparisons).
- `tests/integration/out/figures/*.png` — one `plot_dashboard()` per config.

| ID | Data | Route | Indicator weights | Confounders | IPW |
|---|---|---|---|---|---|
| A1 | `tam_data` | PLS-SEM | (PLS outer) | none | uniform |
| A2 | `tam_data` | PLS-SEM | (PLS outer) | Age + Gender | GPS |
| A3 | `tam_data` | PLS-SEM | (PLS outer) | Age + Gender | binary |
| B1 | `tam_data` | Raw | entropy | none | uniform |
| B2 | `tam_data` | Raw | entropy | Age + Gender | GPS |
| B3 | `tam_data` | Raw | entropy | Age + Gender | binary |
| B4 | `tam_data` | Raw | equal | none | uniform |
| B5 | `tam_data` | Raw | equal | Age + Gender | GPS |
| C1 | `fssm_sim_data` | Raw | entropy | none | uniform |
| C2 | `fssm_sim_data` | Raw | entropy | Age_Group + Discipline | GPS |

Defaults (set in [tests/integration/00_setup.R](tests/integration/00_setup.R)):

- `NBOOT = 500` — seminr bootstrap reps
- `NCA_REP = 1000` — NCA permutations
- `SEED = 2026`

Full run takes ~14 min. Drop `NCA_REP` to 100 for a fast smoke test (~3 min) or raise to 10000 for publication-grade p-values (~1 h).

To run a single configuration interactively: source `tests/integration/00_setup.R`, then run the block for A1–A3 from [tests/integration/01_route_A_pls.R](tests/integration/01_route_A_pls.R) or B1–C2 from [tests/integration/02_route_B_raw.R](tests/integration/02_route_B_raw.R).

---

## Visualization

FSSM includes a comprehensive plotting suite using `ggplot2` + `patchwork`.

### Summary Dashboard

The easiest way to see everything at once: IPMA, Heatmap, Dose-Response, and Bottlenecks.

```r
plot_dashboard(result)
```

### Augmented IPMA

Visualizes Importance vs. Performance, colored by Necessity status.

```r
# Standard IPMA
plot(result, x_axis = "importance", y_axis = "performance", color_by = "necessity")

# Causal Strategy Map (Uplift vs. Consistency)
plot(result, x_axis = "delta", y_axis = "alpha", bubble_size = "performance")
```

### Dose-Response Curves

Shows the causal "uplift": how the probability of the outcome changes as membership in X increases.

```r
plot_dose_response(result)
```

---

## Case-level analysis (per-respondent probabilities)

FSSM computes a fuzzy degree of sufficiency (`mu_S`) and necessity (`mu_N`) for **every respondent × every predictor**. These are the per-case probabilities that get aggregated into α, ε, δ, β. The package exposes them through three convenience functions plus direct list access.

### Where the data lives

After `result <- fssm(...)`:

| Path | Length | Meaning |
|---|---|---|
| `result$membership[[construct]]$mu_S` | n | per-case probability of sufficiency (X meets T_X) |
| `result$membership[[construct]]$mu_not_S` | n | `1 - mu_S` |
| `result$membership[[construct]]$mu_Y` | n | per-case probability of high outcome (Y meets T_Y) |
| `result$membership[[construct]]$mu_N` | n | per-case probability of necessity (X meets b(Y*)) |
| `result$membership[[construct]]$necessity_deficit` | n | `(b(Y*) - X)/U_X` if below bottleneck, else 0 |
| `result$membership[[construct]]$bottleneck_values` | n | `b(Y*)` — the required X for this case |
| `result$weights[[construct]]` | n | GPS / binary IPW / uniform weight |
| `result$data_rescaled` | n × k | 0-100 rescaled construct scores |

### The `cases_fssm()` table

One row per respondent, all the membership and contribution columns:

```r
# Full 174-row table
ct <- as.data.frame(cases_fssm(result, "Adoption_Intention"))

# Pretty preview (first 20 rows)
cases_fssm(result, "Adoption_Intention")

# Export to CSV for the supplementary materials
write.csv(ct, "AI_per_respondent.csv", row.names = FALSE)
```

Columns: `Case, X_star, Y_star, Weight, mu_S, mu_notS, mu_Y, mu_N, Violation, Deficit, Bottleneck, Contrib_Alpha, Contrib_Beta, Contrib_Violation`.

### Practitioner recipes

These four sorts answer the most common practitioner questions. Each assumes `ct <- as.data.frame(cases_fssm(result, "Adoption_Intention"))`.

**Cases where the construct is MOST necessary** — clearest necessity supporters (cleared their bottleneck *and* achieved high Y):

```r
ct$nec_support <- (ct$Violation == 0) * ct$mu_Y
head(ct[order(ct$nec_support, decreasing = TRUE),
        c("Case", "X_star", "Y_star", "mu_N", "mu_Y", "Bottleneck")], 10)
```

**Cases where the construct is LEAST necessary** — necessity violators (high Y achieved without crossing the bottleneck — these are the NCA exceptions that drive ε):

```r
# Convenience wrapper
exceptions_fssm(result, "Adoption_Intention", mu_Y_min = 0.5, mu_N_max = 0.8)

# Or sort the full table by violation severity
head(ct[order(ct$Violation, decreasing = TRUE),
        c("Case", "X_star", "Y_star", "mu_N", "Violation", "Deficit")], 10)
```

**Cases where the construct is MOST sufficient** — clearest typical-sufficiency supporters (these respondents pull α upward):

```r
head(ct[order(ct$Contrib_Alpha, decreasing = TRUE),
        c("Case", "X_star", "Y_star", "mu_S", "mu_Y", "Contrib_Alpha")], 10)
# Contrib_Alpha = Weight × mu_S × mu_Y
```

**Cases where the construct is LEAST sufficient** — sufficiency disconfirmers (high X, low Y — they should have achieved Y but didn't):

```r
ct$suff_disconfirm <- ct$mu_S * (1 - ct$mu_Y)
head(ct[order(ct$suff_disconfirm, decreasing = TRUE),
        c("Case", "X_star", "Y_star", "mu_S", "mu_Y", "suff_disconfirm")], 10)
```

### 2×2 case-type summary

Counts of respondents in each quadrant defined by sufficiency × outcome:

```r
case_summary_fssm(result, "Adoption_Intention")
```

The four buckets:

- **High S, High Y (confirming)** — supports typical sufficiency.
- **High S, Low Y (disconfirming)** — challenges typical sufficiency; if many, α drops.
- **Low S, High Y (exceptions)** — necessity violators; if many, ε rises.
- **Low S, Low Y (expected)** — consistent with the necessity story but uninformative for α.

### Reading the columns

- `mu_S ∈ [0, 1]` — per-respondent **probability of sufficiency** relative to T_X. 1 = clearly above the sufficiency threshold; 0 = clearly below.
- `mu_N ∈ [0, 1]` — per-respondent **probability of necessity** relative to the case-specific bottleneck `b(Y*)`. 1 = case crossed the bar required to achieve its observed Y; < 1 = it didn't.
- `Contrib_Alpha`, `Contrib_Beta`, `Contrib_Violation` — the weighted product each respondent contributes to the α / β / violation-mass numerators. Respondents with high `Contrib_Alpha` are the ones the typical-sufficiency claim rests on.

---

## Diagnostics

FSSM assumes that your measurement model and weighting model are valid. Two functions check this:

```r
# Auto-routes between PLS and Raw branches
check_assumptions_fssm(result)
#   PLS branch: outer weights positivity, reliability (alpha/rhoC/AVE),
#               HTMT discriminant validity, VIF multicollinearity.
#   Raw branch: indicator weighting method, score distributions (floor/ceiling),
#               scale properties, construct correlations as discriminant proxy.
#   Common:     sample size adequacy.

# Red-flag diagnostic: claims support summary + weight ESS + data quality
check_fssm(result)
#   Flags: high fail percentage (>50%), negative crisp delta, high violation mass.
```

Both functions print a structured report and return invisibly a list of diagnostic results.

---

## CE Branch: Extended Causal Estimation

Install the CE branch to access the features below (`devtools::install_github("MarekDejaUJ/FSSM@CE")`).

### Extended Weighting Methods

The `method` argument replaces the deprecated `weighting` argument and supports thirteen methods:

| Method | Estimand | Notes |
|---|:---:|---|
| `"none"` | — | Uniform weights (association only) |
| `"gps"` | ATE | Generalized propensity score — continuous treatment |
| `"binary"` | ATE | Binary IPW at T_X |
| `"ipw"` | ATE | Logistic propensity score |
| `"sipw"` | ATE | Stabilised IPW — reduced variance |
| `"overlap"` | ATO | Overlap weights — equipoise subpopulation |
| `"matching"` | ATT | Matching weights — effect on the treated |
| `"ebal"` | ATE | Entropy balancing — exact moment balance **(recommended)** |
| `"cbps"` | ATE | Covariate balancing propensity score |
| `"aipw"` | ATE | Doubly robust — consistent if either propensity or outcome model is correct |
| `"raking"` | POP | Rake to known population margins |
| `"poststrat"` | POP | Post-stratification to known strata |
| `"kmm"` | ATE | Kernel mean matching — non-parametric distribution matching |

```r
# Entropy balancing (recommended default for CE branch)
result <- fssm(
  input            = boot_tam,
  target_construct = "Technology_Use",
  data             = tam_data,
  scales           = my_scales,
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  method           = "ebal"
)

# Doubly robust — also requires no confounders to be specified as covariates
result_dr <- fssm(..., method = "aipw")

# Raking to known population margins
result_pop <- fssm(
  ...,
  method            = "raking",
  population_margins = list(
    sample     = list(~Role, ~Discipline),
    population = list(role_pop_df, discipline_pop_df)
  )
)
```

Requires `WeightIt` and `cobalt` for balance methods; `survey` for raking/post-stratification; `quadprog` for KMM.

### Bootstrap Confidence Intervals

`bootstrap_fssm()` wraps any `fssm()` result in a nonparametric bootstrap, re-estimating the full pipeline — weights, membership, and all four claims — within every replicate. Default CI type is bias-corrected and accelerated (BCa).

```r
boot <- bootstrap_fssm(result, R = 1000, ci_type = "bca", seed = 42,
                        parallel = TRUE, ncores = 4)
print(boot)    # point estimates + CIs per predictor per claim
summary(boot)  # adds bootstrap SE, claim correlations, failure diagnostics
plot(boot)     # faceted density plots with CI bounds overlaid
```

The returned `fssm_boot` object includes:

- `boot$ci` — data frame: predictor × claim → lower, upper
- `boot$boot_claims` — R × 4 × n_predictors array for downstream coverage analysis
- `boot$claim_correlations` — 4×4 correlation matrix per predictor (α, ε, δ, β are not independent)

### Positivity Diagnostics

Inspect whether propensity score distributions overlap sufficiently between treatment groups before trusting IPW estimates:

```r
check_positivity(result)   # quintiles, extreme PS counts (<0.05 / >0.95), overlap coefficient
plot_positivity(result)    # density overlays for T=1 and T=0 per predictor
```

### Threshold Sensitivity

Reruns all four claims across a grid of outcome thresholds to quantify robustness:

```r
sens <- sensitivity_threshold(result, T_Y_grid = seq(70, 95, by = 5))
plot_sensitivity(sens)   # claim values vs T_Y, faceted by predictor
```

### Analytic Standard Errors

Every `fssm()` result on the CE branch includes fast analytical SEs alongside the claims:

```r
result$se   # data frame: predictor × claim → SE
# δ, ε: weighted-variance formula
# α, β: delta method
# aipw: influence-function based
```

---

## Methodological Workflow

```
┌─────────────────────────────────────────────────────────────────┐
│                       FSSM WORKFLOW                             │
├─────────────────────────────────────────────────────────────────┤
│  Route A: PLS-SEM Weights   │   Route B: Entropy/Equal Weights  │
│  (bootstrapped model)       │   (raw data extraction)           │
└───────────────┬─────────────┴──────────────┬────────────────────┘
                │                            │
                ▼                            ▼
┌─────────────────────────────────────────────────────────────────┐
│  Step 1: Rescaling & Standardization (0-100 Theoretical Range)  │
├─────────────────────────────────────────────────────────────────┤
│  Step 2: NCA Bottleneck Calculation (Ceiling Lines)             │
│          └─> Defines Thresholds T_X for fuzzy membership        │
├─────────────────────────────────────────────────────────────────┤
│  Step 3: Causal Balancing (Weighting)                           │
│          └─> GPS (Continuous) or Binary IPW based on Covariates │
├─────────────────────────────────────────────────────────────────┤
│  Step 4: Fuzzy Logic Causal Claims                              │
│          └─> Calculate α, ε, Δ, β using weighted aggregation    │
└───────────────────────────────┬─────────────────────────────────┘
                                │
                                ▼
                     ┌──────────────────────┐
                     │  Strategic Output    │
                     │  - Dashboard Plots   │
                     │  - Diagnostic Tables │
                     │  - Case-Level Tables │
                     └──────────────────────┘
```

## Key Difference: GPS vs Binary IPW

| Aspect | Binary IPW | GPS (Recommended) |
|---|---|---|
| Treatment | Dichotomized at T_X | Continuous `mu_S ∈ [0, 1]` |
| Information | Lost — all cases at or above T_X collapse to 1 | Preserved — continuous `mu_S ∈ [0, 1]` |
| Output | Two-point comparison | Full dose-response curve |
| Balance | At threshold only | Across entire distribution |
| When to use | Practitioner-friendly threshold framing | Causal inference, ATE estimation |

---

## Citation

If you use FSSM in your research, please cite:

```bibtex
@article{deja2026fssm,
  title   = {Fuzzy Subjective Structure Model: A Hybrid Causal Procedure for Information Behaviour Research},
  author  = {Deja, Marek},
  journal = {Proceedings of ISIC 2026},
  year    = {2026},
  note    = {R package version 0.3.0},
  url     = {https://github.com/MarekDejaUJ/FSSM}
}
```

## Author

**Marek Deja** — Assistant Professor, Jagiellonian University, Kraków, Poland

Email: [marek.deja@uj.edu.pl](mailto:marek.deja@uj.edu.pl)
