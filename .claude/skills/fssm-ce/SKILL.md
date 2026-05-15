---
name: fssm-causal-estimation
description: >
  Implement the Causal Estimation (CE) extension for the FSSM R package.
  This skill covers adding multiple causal weighting methods (IPW, SIPW, overlap,
  matching, entropy balancing, CBPS, AIPW, raking, post-stratification),
  refactoring the weight dispatcher, bootstrap confidence intervals, positivity
  diagnostics, threshold sensitivity analysis, expanding diagnostics, and updating
  the dashboard. Use this skill whenever working on the CE branch of the FSSM
  package, implementing weighting methods, building bootstrap_fssm, adding
  BCa intervals, implementing positivity checks, running sensitivity analyses,
  building AIPW claims, fixing the dashboard, running R CMD check, devtools::test,
  or any R package development task on this branch.
---

# FSSM Causal Estimation (CE) Extension

## What This Skill Covers

You are extending the **Fuzzy Subjective Structure Model (FSSM)** R package with a
unified causal estimation weighting system, bootstrap inference, positivity diagnostics,
and threshold sensitivity analysis. The CE branch adds 10+ weighting methods, BCa
confidence intervals for all four claims, joint claim distributions, and tools that
make the package ready for both publication and downstream simulation studies.

## Package Context

FSSM extends Necessary Condition Analysis (NCA) with fuzzy logic. It computes four
causal claims per predictor–outcome pair:

| Claim | Symbol | Meaning |
|-------|--------|---------|
| Typical Sufficiency | α | P(Y is sufficient \| X is sufficient) |
| Typical Necessity | β | P(X is necessary \| Y is necessary) |
| Probabilistic Sufficiency | δ | Uplift in Y from having sufficient X |
| Probabilistic Necessity | ε | Drop in Y from lacking sufficient X |

## Architecture Decisions (Locked)

1. **Single `method` argument** — estimand derived from method. Exception: `ebal`.
2. **Weights are per-construct** — dispatcher called once per predictor in the loop.
3. **Binarize at T_X** for balance-based methods. GPS is the only continuous option.

## The Unified Dispatcher Contract

Every weight provider returns:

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
| kmm | ATE | Kernel mean matching — non-parametric distribution matching |

## Mathematical Formulations

All binary methods use: `T_i = 1{X_i >= T_X}`, `e(Z_i) = Pr(T_i=1 | Z_i)`, `p = Pr(T=1)`.

- **IPW**: `w_i = T_i/e_i + (1-T_i)/(1-e_i)`
- **SIPW**: `w_i = T_i·p/e_i + (1-T_i)(1-p)/(1-e_i)`
- **Overlap**: `w_i = T_i·(1-e_i) + (1-T_i)·e_i`
- **Matching**: `w_i = T_i + (1-T_i)·e_i/(1-e_i)`
- **Entropy balancing**: minimize `Σ w_i log w_i` subject to moment balance constraints
- **CBPS**: GMM estimation satisfying both propensity and balance moments
- **AIPW**: augmented estimator using outcome models `m_t(Z)` — NOT just weights
- **KMM**: minimize MMD: `min_w (1/n²) wᵀKw - (2/nm) wᵀκ` s.t. `0 ≤ w_i ≤ B`
  where K = kernel matrix (RBF default), κ = cross-kernel vector

---

## Bootstrap & Inference Specification

### Why This Is a Package Feature, Not Simulation Infrastructure

The simulation study will `library(FSSM)` and call `bootstrap_fssm()`. It needs:
- The `boot_claims` array to compute coverage (does the CI contain truth?)
- BCa intervals that correctly account for weight estimation uncertainty
- Joint claim distributions (the four claims are correlated)

These must exist as exported package functions before any simulation can run.

### `bootstrap_fssm()` Contract

```r
bootstrap_fssm(fssm_result, R = 2000, ci_type = "bca",
                ci_level = 0.95, seed = NULL, parallel = FALSE, ncores = NULL)
```

Returns an S3 object of class `"fssm_boot"`:

```r
list(
  claims             = data.frame,        # point estimates (predictor × claim)
  boot_claims        = array,             # R × 4 × n_predictors (THE simulation interface)
  ci                 = data.frame,        # predictor, claim, lower, upper, ci_type, ci_level
  claim_correlations = list,              # per-predictor 4×4 correlation matrix
  diagnostics        = list(R, ci_type, ci_level, n_failures, failure_rate, boot_se, seed),
  method             = character,
  estimand           = character,
  call               = match.call()
)
```

### Critical: Full Pipeline Re-estimation Per Replicate

Each bootstrap replicate MUST:
1. Resample rows (respondent-level, with replacement)
2. Recompute construct scores / latent scores from resampled data
3. Re-estimate propensity model and recompute weights
4. Recompute all four claims (α, β, δ, ε) per predictor

If step 3 is skipped, CIs will be too narrow — they miss the uncertainty in weight
estimation. This is the most common bootstrap implementation error for IPW methods.

### BCa Interval Specification

BCa (bias-corrected and accelerated) is the default because:
- ε and β are often bounded near zero → skewed bootstrap distributions
- BCa handles skewness without transformation
- BCa is standard in the causal inference literature

Implementation:
- Bias correction: `z0 = qnorm(mean(boot_theta < theta_hat))`
- Acceleration: jackknife influence values on the original sample
- Fallback: if BCa fails (degenerate distribution), use percentile + warning
- Do NOT implement studentized (nested bootstrap, 2× cost, minimal gain for fuzzy claims)

Also implement `ci_type = "perc"` (plain percentile) for users who want it.

### Joint Claim Distributions

The four claims are NOT statistically independent. They are all functions of the same
joint distribution of (X*, Y*, W). High correlations mean "supported on 3 of 4 claims"
is weaker evidence than naive testing suggests.

`claim_correlations` stores per-predictor 4×4 correlation matrices computed from
the bootstrap distribution. This enables:
- Simulation to assess joint coverage properties
- Paper to report whether claim support patterns are redundant

### Analytic SEs (Fast Approximation)

For non-AIPW methods, implement approximate SEs without bootstrap:
- δ, ε are weighted means → SE from `sqrt(Σ w_i² (y_i - ȳ_w)²) / (Σ w_i)²`
- α, β are weighted ratios → delta-method SE

Store in `fssm_result$se` (data.frame: predictor × claim → se).
Document as approximate; simulation can use for quick screening before expensive bootstrap.

---

## Positivity Diagnostics Specification

### `check_positivity(fssm_result)`

Reports IPW assumption diagnostics per predictor:
- Propensity score distribution summary (min, Q1, median, Q3, max) per treatment group
- Count and proportion of extreme propensities (< 0.05 or > 0.95)
- Overlap coefficient between treated/control propensity distributions

### `plot_positivity(fssm_result)`

Propensity overlap density plot:
- Overlaid or stacked densities for T=1 and T=0
- Vertical lines at trimming quantiles if trimming was applied
- One panel per predictor
- For `method = "none"`: informative message, not error

Critical for both publication (reviewers will ask) and simulation (verifying DGP
produces adequate overlap).

---

## Threshold Sensitivity Specification

### `sensitivity_threshold(fssm_result, T_Y_grid = seq(70, 95, by = 5))`

Reruns FSSM at each T_Y value, holding everything else constant.
Returns: predictor × claim × T_Y → claim_value.

Enables the paper statement: "Claims are robust to threshold choice within [75, 90]"
or reveals "α drops sharply below T_Y = 80" — either is informative.

### `plot_sensitivity(sensitivity_result)`

Line plot: claim values vs T_Y, faceted by predictor, colored by claim.

### Optional: `sensitivity_membership(fssm_result, mu_type)`

Reruns with different membership function shapes (linear, sigmoid, step).
Reports robustness to membership function choice.

---

## AIPW Is Structurally Different

AIPW does not fit the "just weights" pattern. It requires outcome models `m_0(Z)` and
`m_1(Z)`. Implement via a parallel `calculate_aipw_claims()` function:

```r
if (method == "aipw") {
  claims <- calculate_aipw_claims(membership, X_star, mu_Y, T_i, propensity, outcome_models)
} else {
  claims <- calculate_all_claims(membership, ..., weights = w$weights)
}
```

AIPW influence-function SEs populate `fssm_result$se` the same way analytic SEs do
for other methods — same interface, different computation.

`bootstrap_fssm()` with AIPW must re-fit outcome models within each replicate.

---

## Diagnostics Strategy

Diagnostics are **route-aware** and **method-aware**:

- **Propensity methods** (gps, ipw, sipw): ESS, weight CV, propensity R²
- **Balance methods** (ebal, overlap, matching, cbps): SMD before/after via `cobalt::bal.tab()`
- **AIPW**: influence-function SE, outcome model R²/deviance
- **Survey methods** (raking, poststrat): design effect, effective sample size
- **All methods**: ESS, ESS ratio, max-to-mean weight ratio
- **Positivity** (all propensity-based): overlap coefficient, extreme propensity count
- **Bootstrap**: failure rate, BCa diagnostics, claim correlations

Flag if any |SMD| > 0.10 after weighting in `check_fssm`.

---

## Dashboard Fixes (Known Issues)

1. **IPMA bubble**: size = NCA_d (not Performance). Keep necessity color.
2. **Dose-response**: facet or bold active curve. Annotate non-monotonicity.
3. **NCA bottleneck**: move "Target = 85" label. Shorten to "T = 85".
4. **Duplicate legends**: collapse via `patchwork::plot_layout(guides = "collect")`.
5. **Route B**: swap IPMA for NCA_d vs Performance when Importance is NA.
6. **New**: add CI error bars to heatmap if `fssm_boot` result available.

---

## Dependencies

| Package | Role | Import type |
|---------|------|-------------|
| WeightIt | IPW, overlap, matching, ebal, cbps | Suggests |
| cobalt | Balance diagnostics (SMD) | Suggests |
| survey | Raking, post-stratification | Suggests |
| quadprog | KMM quadratic programming solver | Suggests |
| parallel | Parallel bootstrap (base R) | — |
| future.apply | Portable parallel bootstrap | Suggests |
| patchwork | Dashboard layout | Imports (likely existing) |

---

## File Organization

```
R/
├── fssm_weights.R          # Unified dispatcher
├── fssm_weights_helpers.R  # .weights_gps, .weights_weightit, etc.
├── fssm_bootstrap.R        # bootstrap_fssm(), BCa, print/summary/plot methods
├── fssm_positivity.R       # check_positivity(), plot_positivity()
├── fssm_sensitivity.R      # sensitivity_threshold(), plot_sensitivity()
├── fssm_aipw.R             # calculate_aipw_claims(), fit_outcome_models()
├── fssm_diagnostics.R      # .common_diagnostics, check_fssm extensions
├── fssm_plot.R             # Dashboard fixes
tests/
├── test-bootstrap.R        # BCa, shape, reproducibility, parallel
├── test-positivity.R       # Overlap diagnostics
├── test-sensitivity.R      # Threshold sensitivity
├── test-analytic-se.R      # Fast SE approximation
├── test-weights-dispatch.R # Dispatcher contract
├── test-weights-balance.R  # SMD after weighting
├── test-weights-weightit.R # WeightIt methods
├── test-aipw-claims.R      # AIPW shape, double robustness
├── test-backward-compat.R  # Legacy weighting= arg
├── test-dashboard.R        # Route A/B, legends, methods
```

---

## Backward Compatibility

- `weighting = "gps"` / `"binary"` → alias + `.Deprecated()` for two minor versions.
- All existing tests pass byte-identical after each phase.

## Validation Data (A1 Worked Example)

- Adoption_Intention: α=0.82, β=0.98, δ=0.34, ε=0.51
- Compatibility: α=0.66, β=0.98, δ=0.16, ε=0.49

## Validation Checklist (Per Phase)

- [ ] `devtools::check()` — 0 errors, 0 warnings
- [ ] All new functions have roxygen2 documentation
- [ ] `testthat` covers happy path + edge cases
- [ ] `print.fssm` / `summary.fssm` updated if output shape changed
- [ ] Existing tests unchanged and passing
- [ ] NAMESPACE updated

## Token Efficiency

- **No narration.** Don't say "I'll now proceed to implement..." — just do it.
- **No restatement.** Don't echo back what the task is before starting.
- **Progress reports: one line.** "✓ 3.1 done. Starting 3.2." Not a paragraph.
- **Code comments: only when logic is non-obvious.** No comments restating the function name or what a clearly-named variable holds. Roxygen2 @param/@return required but concise.
- **No inline praise.** Don't say "Great question" or "That's a good approach."
- **Errors: quote exact, fix immediately.** Don't explain what the error means if the fix is obvious.
- **PLAN.md updates: checkbox + one-line log entry.** Not a summary paragraph.
- **When stuck: state problem → state what was tried → ask.** Three lines max.
- **No new code comments beyond roxygen2.** Internal helpers get `# ----` section breaks only. No prose comments inside function bodies unless the logic would confuse a future reader.