---
name: fssm-causal-estimation
description: >
  Implement the Causal Estimation (CE) extension for the FSSM R package.
  This skill covers adding multiple causal weighting methods (IPW, SIPW, overlap,
  matching, entropy balancing, CBPS, AIPW, raking, post-stratification) to the
  existing FSSM framework, refactoring the weight dispatcher, expanding diagnostics,
  and updating the dashboard. Use this skill whenever working on the CE branch of
  the FSSM package, implementing new weighting methods, refactoring
  compute_fssm_weights, adding cobalt/WeightIt integration, building AIPW claim
  calculation, or fixing the four-panel dashboard. Also use when running R CMD check,
  devtools::test, or any R package development task on this branch.
---

# FSSM Causal Estimation (CE) Extension

## What This Skill Covers

You are extending the **Fuzzy Subjective Structure Model (FSSM)** R package with a
unified causal estimation weighting system. The CE branch adds 10+ weighting methods
to the existing GPS/binary dispatch, a standardized weight-provider contract, expanded
diagnostics via cobalt, and AIPW (doubly robust) as an alternative estimation path.

## Package Context

FSSM extends Necessary Condition Analysis (NCA) with fuzzy logic. It computes four
causal claims per predictor–outcome pair:

| Claim | Symbol | Meaning |
|-------|--------|---------|
| Typical Sufficiency | α | P(Y is sufficient \| X is sufficient) |
| Typical Necessity | β | P(X is necessary \| Y is necessary) |
| Probabilistic Sufficiency | δ | Uplift in Y from having sufficient X |
| Probabilistic Necessity | ε | Drop in Y from lacking sufficient X |

Currently, confounding is handled by two weighting methods dispatched via `weighting = c("gps", "binary")` inside `fssm()`. The CE extension widens this to a unified dispatcher.

## Architecture Decisions (Locked)

These three decisions are settled and must not be revisited:

1. **Single `method` argument** — not `method` + `estimand`. The estimand is derived
   from the method (overlap → ATO, matching → ATT, etc.). Exception: `ebal` accepts
   `estimand = "ATE"` or `"ATT"` as the only user-supplied estimand choice.

2. **Weights are per-construct** — each predictor gets its own weight vector because
   "treatment" = "high μ_S for this construct" differs across predictors. The dispatcher
   is called once per construct inside the existing predictor loop.

3. **Binarize at T_X** for all balance-based methods — `T_i = 1{X_i >= T_X}`. GPS
   is the only continuous-treatment method. This keeps math clean and enables direct
   use of WeightIt's binary-treatment API.

## The Unified Dispatcher Contract

Every weight provider must return:

```r
list(
  weights      = numeric(n),   # normalized to sum to 1
  method       = character(1),
  estimand     = character(1),  # "ATE", "ATT", "ATO", "POP", or NA
  propensity   = numeric(n) | NULL,
  diagnostics  = list(ess, ess_ratio, weight_cv, r2, balance_smd, ...),
  call         = match.call()
)
```

## Method–Estimand Mapping

| Method | Estimand | Description |
|--------|----------|-------------|
| none | NA | Uniform weights, associational |
| gps | ATE | Continuous-treatment GPS (existing) |
| binary / ipw | ATE | Basic inverse probability weighting |
| sipw | ATE | Stabilized IPW (lower variance) |
| overlap | ATO | Overlap weights — equipoise subpopulation |
| matching | ATT | Matching weights — effect on treated |
| ebal (ATE) | ATE | Entropy balancing, ATE target |
| ebal (ATT) | ATT | Entropy balancing, ATT target |
| cbps | ATE | Covariate balancing propensity score |
| aipw | ATE | Doubly robust, requires outcome model |
| raking | POP | Match known population margins |
| poststrat | POP | Match known population strata |

## Mathematical Formulations

All binary methods use: `T_i = 1{X_i >= T_X}`, `e(Z_i) = Pr(T_i=1 | Z_i)`, `p = Pr(T=1)`.

- **IPW**: `w_i = T_i/e_i + (1-T_i)/(1-e_i)`
- **SIPW**: `w_i = T_i·p/e_i + (1-T_i)(1-p)/(1-e_i)`
- **Overlap**: `w_i = T_i·(1-e_i) + (1-T_i)·e_i`
- **Matching**: `w_i = T_i + (1-T_i)·e_i/(1-e_i)`
- **Entropy balancing**: minimize `Σ w_i log w_i` subject to moment balance constraints
- **CBPS**: GMM estimation satisfying both propensity and balance moments
- **AIPW**: augmented estimator using outcome models `m_t(Z)` — NOT just weights

## AIPW Is Structurally Different

AIPW does not fit the "just weights" pattern. It requires outcome models `m_0(Z)` and
`m_1(Z)`. Implement via a parallel `calculate_aipw_claims()` function that returns the
same shape as `calculate_all_claims()`:

```r
if (method == "aipw") {
  claims <- calculate_aipw_claims(membership, X_star, mu_Y, T_i, propensity, outcome_models)
} else {
  claims <- calculate_all_claims(membership, ..., weights = w$weights)
}
```

Default outcome models: weighted GLM (binomial or beta-regression) of μ_Y on
confounders, fit separately within T=0 and T=1 groups.

## Diagnostics Strategy

Diagnostics must be **route-aware**:

- **Propensity methods** (gps, ipw, sipw): ESS, weight CV, propensity R²
- **Balance methods** (ebal, overlap, matching, cbps): SMD before/after via `cobalt::bal.tab()`
- **AIPW**: influence-function SE, both model diagnostics
- **Survey methods** (raking, poststrat): design effect, effective sample size
- **All methods**: ESS, ESS ratio, max-to-mean weight ratio

Flag if any |SMD| > 0.10 after weighting in `check_fssm`.

## Dashboard Fixes (Known Issues)

The four-panel dashboard has these issues to resolve:

1. **IPMA bubble (top-left)**: bubble size redundantly encodes Performance (already the
   y-axis). Change bubble size to `NCA_d`. All bubbles are blue because all predictors
   are necessary — keep the encoding but document it.
2. **Dose-response (bottom-left)**: visually crowded with 5 overlapping curves. Consider
   faceting. Annotate non-monotonicity if present (e.g., Emotional_Value bending down
   after μ_S ≈ 0.75).
3. **NCA bottlenecks (bottom-right)**: "Target = 85" label collides with y-axis tick.
   Move or shorten to "T = 85".
4. **Duplicate legends**: two "Construct" legends at bottom. Collapse to one shared legend
   via `patchwork::plot_layout(guides = "collect")`.
5. **Route portability**: Route B has no PLS-SEM Importance → IPMA panel breaks. Detect
   route and swap panel (e.g., NCA_d vs Performance) or drop gracefully.

## Dependencies

| Package | Role | Import type |
|---------|------|-------------|
| WeightIt | IPW, overlap, matching, ebal, cbps | Suggests |
| cobalt | Balance diagnostics (SMD) | Suggests |
| survey | Raking, post-stratification | Suggests |
| AIPW (or custom) | Doubly robust estimation | Suggests |
| patchwork | Dashboard layout | Imports (likely existing) |

## File Organization

```
R/
├── fssm_weights.R          # Unified dispatcher + all weight helpers
├── fssm_weights_helpers.R  # .weights_gps, .weights_weightit, .weights_aipw, etc.
├── fssm_aipw.R             # calculate_aipw_claims() + fit_outcome_models()
├── fssm_diagnostics.R      # .common_diagnostics, check_fssm extensions
├── fssm_plot.R             # Dashboard fixes (or existing plot file)
tests/
├── test-weights-dispatch.R # Dispatcher returns correct shape for all methods
├── test-weights-balance.R  # SMD < 0.10 after weighting for balance methods
├── test-aipw-claims.R      # AIPW claims match shape of standard claims
├── test-backward-compat.R  # weighting="gps" still works via alias
├── test-dashboard.R        # Dashboard renders for both Route A and Route B
```

## Backward Compatibility

- Keep `weighting = "gps"` and `weighting = "binary"` working.
- Alias them to `method = "gps"` / `method = "binary"` internally.
- Issue `.Deprecated()` warning for two minor versions.
- All existing tests must pass byte-identical after Phase 1.

## Key R Patterns

When implementing WeightIt wrappers:

```r
.weights_weightit <- function(T_i, data, confounders, wi_method, wi_estimand, stabilize) {
  if (!requireNamespace("WeightIt", quietly = TRUE)) {
    stop("Install 'WeightIt' for method='", wi_method, "': install.packages('WeightIt')")
  }
  fml <- as.formula(paste("T_i ~", paste(confounders, collapse = " + ")))
  wdat <- cbind(T_i = T_i, data[, confounders, drop = FALSE])
  W <- WeightIt::weightit(fml, data = wdat, method = wi_method,
                           estimand = wi_estimand, stabilize = stabilize)
  list(
    weights    = W$weights,
    method     = wi_method,
    estimand   = wi_estimand,
    propensity = W$ps,
    diagnostics = list()
  )
}
```

## Validation Checklist (Per Phase)

Before marking any phase complete:

- [ ] `devtools::check()` passes with 0 errors, 0 warnings
- [ ] All new functions have roxygen2 documentation
- [ ] `testthat` tests cover happy path + edge cases (NULL confounders, single confounder, all-treated, all-control)
- [ ] `print.fssm` displays estimand line
- [ ] Existing tests unchanged and passing
- [ ] NAMESPACE updated (exports, Suggests)
