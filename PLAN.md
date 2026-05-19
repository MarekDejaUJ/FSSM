# PLAN.md — CE Branch Implementation Roadmap

## Overview

Six phases plus KMM, shipped as independent PRs. Each phase is independently useful and
testable. **Do not skip phases or reorder.** Phase 1 de-risks everything; Phase 2
delivers 80% of the weighting value; Phase 3 makes the package simulation-ready
and publication-ready (bootstrap CIs, diagnostics); Phase 5 is the publishable
AIPW contribution; Phase 7 adds non-parametric distribution matching.

**Current status:** Phases 1–7 complete

---

## Phase 1 — Refactor (No New Methods) ✅

**Goal:** Build the unified dispatcher, migrate existing GPS and binary code into the
new contract. Zero behavior change — all existing tests must pass byte-identical.

**This is the de-risking step.** If this breaks anything, stop and fix before proceeding.

### Tasks

- [x] **1.1 — Create branch and scaffold**
- [x] **1.2 — Create `R/fssm_weights.R` with `compute_fssm_weights()`**
- [x] **1.3 — Create `R/fssm_weights_helpers.R`**
- [x] **1.4 — Wire dispatcher into `fssm()`**
- [x] **1.5 — Add `estimand` to fssm output object**
- [x] **1.6 — Tests for Phase 1** — 96/96 pass
- [x] **1.7 — `devtools::check()` passes clean** — 0 errors, 0 warnings
- [x] **1.8 — Commit and tag: `CE-phase-1-complete`**

### Acceptance Criteria ✅

- All pre-existing tests pass with zero changes
- A1 worked example produces identical claim values
- `print.fssm()` shows estimand
- `weighting` argument still works with deprecation warning

---

## Phase 2 — WeightIt Methods ✅

**Goal:** Add sipw, overlap, matching, ebal, cbps via WeightIt. Add cobalt balance
diagnostics. This phase delivers 80% of the methodological value.

### Tasks

- [x] **2.1 — Add WeightIt and cobalt to DESCRIPTION Suggests**
- [x] **2.2 — Implement `.weights_weightit()` helper**
- [x] **2.3 — Wire new methods into dispatcher**
- [x] **2.4 — Implement cobalt-based balance diagnostics**
- [x] **2.5 — Update `check_fssm()` for balance methods**
- [x] **2.6 — Tests for Phase 2** — 299/299 pass
- [x] **2.7 — `devtools::check()` passes clean** — 0 errors, 0 warnings
- [x] **2.8 — Commit and tag: `CE-phase-2-complete`**

### Acceptance Criteria ✅

- 6 new methods work end-to-end through `fssm()`
- `check_fssm()` prints SMD tables for balance methods
- WeightIt/cobalt only loaded when needed (Suggests, not Imports)
- All Phase 1 tests still pass

---

## Phase 3 — Bootstrap & Inference (Simulation-Readiness)

**Goal:** Make the FSSM package produce confidence intervals, joint claim distributions,
positivity diagnostics, and threshold sensitivity analysis. These are package-level
features that any downstream consumer (including simulation studies) requires. Without
this phase, the package cannot produce CIs, cannot be coverage-tested, and cannot
report sensitivity bands — all non-negotiable for the IJIM paper.

**Why now, before survey/AIPW:** Bootstrap CIs and sensitivity analysis work with
every weighting method already implemented (none, gps, binary, ipw, sipw, overlap,
matching, ebal, cbps). Phase 4 and 5 inherit this machinery. The simulation study
will `library(FSSM)` and call these functions; they must exist in the package.

### Tasks

- [x] **3.1 — Create `R/fssm_bootstrap.R` with `bootstrap_fssm()`**
  - User-facing function wrapping `fssm()` in nonparametric bootstrap:
    ```r
    bootstrap_fssm(fssm_result, R = 2000, ci_type = "bca",
                    ci_level = 0.95, seed = NULL, parallel = FALSE,
                    ncores = NULL)
    ```
  - **Critical requirement:** each bootstrap replicate must re-estimate the
    full pipeline — resample respondents, recompute construct scores,
    re-estimate propensity model, recompute weights, recompute all four claims.
    If weights are not re-estimated per replicate, CIs understate uncertainty.

- [x] **3.2 — Define `fssm_boot` S3 class and return object**
  - Required components (this is the simulation interface):
    - `claims` — point estimates data.frame (predictor × claim)
    - `boot_claims` — R × 4 × n_predictors array (the key simulation interface:
      simulation extracts this to compute coverage, bias, MCSE)
    - `ci` — data.frame (predictor, claim, lower, upper, ci_type, ci_level)
    - `claim_correlations` — per-predictor 4×4 correlation matrix from bootstrap
      (the four claims are not independent; joint distributions matter)
    - `diagnostics` — R, ci_type, ci_level, n_failures, failure_rate, boot_se, seed
    - `method`, `estimand`, `call`

- [x] **3.3 — Implement BCa (bias-corrected and accelerated) intervals**
  - Default CI type. Handles skewed distributions of ε and β near zero.
  - BCa needs: bias correction z0 = `qnorm(mean(boot_theta < theta_hat))`,
    acceleration from jackknife influence values.
  - Also implement `ci_type = "perc"` (plain percentile) as fallback.
  - If BCa fails (all bootstrap values identical), fall back to percentile + warning.
  - Do NOT implement studentized (nested bootstrap, 2× cost, marginal benefit).

- [x] **3.4 — Implement parallel bootstrap**
  - `parallel::mclapply` (Unix) or `parallel::parLapply` (Windows),
    or `future.apply::future_lapply` if available.
  - `parallel = FALSE` default for reproducibility in tests.
  - Seed: `set.seed()` sequential, `parallel::clusterSetRNGStream()` L'Ecuyer-CMRG
    for reproducible parallel.

- [x] **3.5 — `print.fssm_boot()` and `summary.fssm_boot()`**
  - Compact table: point estimate + CI per predictor per claim.
  - Summary adds bootstrap SE, claim correlations, failure diagnostics.

- [x] **3.6 — `plot.fssm_boot()` bootstrap distribution visualization**
  - Density plots of bootstrap distributions per claim.
  - Overlay CI bounds and point estimate.
  - Faceted by predictor, paneled by claim.
  - Useful for diagnosing skewness, multimodality, boundary pileup at 0 or 1.

- [x] **3.7 — Create `R/fssm_positivity.R` with positivity diagnostics**
  - `check_positivity(fssm_result)` — exported:
    - Per-predictor propensity distribution summary (min, Q1, median, Q3, max)
      within each treatment group
    - Count/proportion of extreme propensities (< 0.05 or > 0.95)
    - Overlap coefficient between treated/control distributions
  - `plot_positivity(fssm_result)` — propensity overlap density plot:
    - Overlaid densities for T=1 and T=0
    - Vertical lines at trimming quantiles if applied
    - One panel per predictor
  - For `method = "none"`: informative message, not error.

- [x] **3.8 — Create `R/fssm_sensitivity.R` with threshold sensitivity**
  - `sensitivity_threshold(fssm_result, T_Y_grid = seq(70, 95, by = 5))`:
    - Reruns FSSM at each T_Y, holding everything else constant
    - Returns: predictor × claim × T_Y → claim_value
    - Enables paper statement: "claims robust within [75, 90]"
  - `plot_sensitivity(sensitivity_result)`:
    - Line plot: claim values vs T_Y, faceted by predictor, colored by claim
  - Optional: `sensitivity_membership(fssm_result, mu_type = c("linear","sigmoid","step"))`
    - Reruns with different membership functions; reports robustness

- [x] **3.9 — Analytic SEs (fast approximation without bootstrap)**
  - For non-AIPW methods:
    - δ, ε are weighted means → SE from weighted variance formula
    - α, β are weighted ratios → delta-method SE
  - Store in `fssm_result$se` data.frame (predictor × claim → se)
  - Document as "approximate; use bootstrap_fssm() for publication CIs"
  - Simulation uses these for quick screening before expensive bootstrap runs

- [x] **3.10 — Tests for Phase 3**
  - `test-bootstrap.R`:
    - Returns `fssm_boot` with all required components
    - `boot_claims` has correct dimensions (R × 4 × n_predictors)
    - BCa CIs contain point estimates (sanity, not guaranteed but typical)
    - Percentile CIs match manual quantile computation
    - CIs narrow as R increases (R=100 wider than R=1000 on average)
    - Failed replicates counted and excluded
    - `claim_correlations` is valid correlation matrix (symmetric, diag=1)
    - Reproducible with seed (sequential mode)
    - Runs with all Phase 1+2 weighting methods
  - `test-positivity.R`:
    - Returns propensity summaries per predictor
    - Flags extreme propensities correctly
    - `plot_positivity()` returns ggplot without error
    - `method = "none"` handled gracefully
  - `test-sensitivity.R`:
    - Returns data frame with correct structure
    - All claim values in [0, 1] across T_Y grid
    - Different T_Y → different claim values
    - `plot_sensitivity()` returns ggplot without error
  - `test-analytic-se.R`:
    - `fssm_result$se` populated for all weighting methods
    - SEs positive and finite
    - Roughly consistent with bootstrap SE (within factor of 2)

- [x] **3.11 — Documentation**
  - Roxygen2 for all new exported functions
  - `bootstrap_fssm` docs explicitly state weights re-estimated per replicate
  - Vignette section: "Inference and Sensitivity Analysis"

- [x] **3.12 — `devtools::check()` passes clean** — 0 errors, 0 warnings, 0 notes
- [x] **3.13 — Commit and tag: `CE-phase-3-complete`**

### Acceptance Criteria

- `bootstrap_fssm()` produces BCa CIs for all four claims across all methods
- Bootstrap re-estimates weights within each replicate
- `boot_claims` array exposed for downstream coverage computation
- Joint claim correlations available per predictor
- Parallel bootstrap works and is reproducible with seed
- `check_positivity()` reports propensity overlap diagnostics
- `sensitivity_threshold()` produces sensitivity bands across T_Y grid
- Analytic SEs available as fast approximation
- All Phase 1 + Phase 2 tests still pass
- Simulation script can do:
  ```r
  library(FSSM)
  result <- fssm(data, predictors, outcome, method = "ebal", confounders = ...)
  boot <- bootstrap_fssm(result, R = 2000, ci_type = "bca", parallel = TRUE)
  boot$boot_claims   # R × 4 × p array → coverage computation
  boot$ci             # CIs → paper table
  check_positivity(result)  # overlap diagnostics
  sensitivity_threshold(result, T_Y_grid = seq(70, 95, 5))  # sensitivity bands
  ```

---

## Phase 4 — Survey Methods

**Goal:** Add raking and post-stratification. New argument `population_margins`.

### Tasks

- [x] **4.1 — Add survey to DESCRIPTION Suggests**
  - `Suggests: ..., survey (>= 4.0)`

- [x] **4.2 — Implement `.weights_raking()` helper**
  - Uses `survey::svydesign()` + `survey::rake()`
  - Accepts `population_margins` as a list with `$sample` and `$population` components
  - `$sample` — list of formulas defining margin variables (e.g., `list(~Role, ~Discipline)`)
  - `$population` — list of data frames with population counts/proportions for each margin
  - Returns contract-compliant list with `estimand = "POP"`
  - `requireNamespace("survey")` guard with informative error

- [x] **4.3 — Implement `.weights_poststrat()` helper**
  - Uses `survey::postStratify()` or manual strata weighting
  - User provides strata variable name + known population proportions per stratum
  - Returns contract-compliant list with `estimand = "POP"`
  - Handle edge case: empty strata in the sample → warning + merge with nearest stratum

- [x] **4.4 — Add `population_margins` argument to `fssm()`**
  - Validate: required when `method %in% c("raking", "poststrat")`, ignored otherwise
  - Clear error message if missing: "method='raking' requires population_margins.
    See ?fssm for format."
  - Validate structure: must be a list with `$sample` and `$population` components

- [x] **4.5 — Update `print.fssm()` for survey methods**
  - Display: `Estimand: POP (raked to: Role, Discipline)` — extract margin variable
    names from `population_margins$sample` formulas

- [x] **4.6 — Document that raking targets population description, not causal inference**
  - In roxygen2 docs for `fssm()` and `compute_fssm_weights()`
  - In vignette: dedicated subsection explaining POP estimand
  - In `print.fssm()` note: "Note: POP estimand describes weighted population
    averages, not causal effects. For causal claims, use method='ebal' or 'ipw'."
  - The four claims under raking are population averages, not ATEs

- [x] **4.7 — Support `base_weights` argument**
  - New argument in `fssm()`: `base_weights = NULL`
  - For combining raking (population weights) with causal adjustment (ebal/ipw)
  - WeightIt supports `s.weights` for exactly this — pass `base_weights` as
    `s.weights` to `.weights_weightit()`
  - This enables the workflow: rake first for population representativeness,
    then ebal for confounding adjustment on top
  - Validate: must be numeric vector of length n, or NULL
  - Document the combined workflow with example in roxygen2

- [x] **4.8 — Verify `bootstrap_fssm()` works with survey methods**
  - Bootstrap must re-rake within each replicate:
    1. Resample respondents
    2. Recompute survey design on resampled data
    3. Re-rake to population margins
    4. Recompute claims with new raking weights
  - For post-stratification: re-stratify and reweight per replicate
  - For combined raking + causal: re-rake first, then re-estimate causal weights
  - Add a test confirming bootstrap CIs are produced for raking method

- [x] **4.9 — Tests for Phase 4** — 370/370 pass, 1 raking test skipped locally because `survey` is not installed
  - `test-weights-survey.R`:
    - Raking with known margins produces expected weighted proportions
      (weighted marginal distributions match population targets within tolerance)
    - Post-stratification with known strata produces expected weights
      (weight for stratum s = pop_prop_s / sample_prop_s)
    - `population_margins = NULL` with `method = "raking"` → informative error
    - Malformed `population_margins` (missing `$sample` or `$population`) → clear error
    - Combined raking + ebal via `base_weights` produces weights that satisfy
      both margin constraints and covariate balance
    - Empty stratum in sample handled gracefully
  - `test-integration-survey.R`:
    - `fssm(..., method = "raking", population_margins = ...)` runs end-to-end
    - `fssm(..., method = "poststrat", population_margins = ...)` runs end-to-end
    - `print.fssm()` displays "Estimand: POP (raked to: ...)"
    - `check_fssm()` output includes survey weight diagnostics
    - `bootstrap_fssm()` runs with raking and produces CIs
  - All Phase 1 + 2 + 3 tests still pass

- [x] **4.10 — `devtools::check()` passes clean** — 0 errors, 0 warnings; 1 transient future-timestamp NOTE
- [x] **4.11 — Commit and tag: `CE-phase-4-complete`**

### Acceptance Criteria

- Raking and post-stratification work end-to-end through `fssm()`
- Documentation clearly distinguishes POP estimand from ATE/ATT/ATO
- `base_weights` enables combined survey + causal adjustment
- `bootstrap_fssm()` works with survey methods (re-rakes per replicate)
- All prior tests still pass

---

## Phase 5 — AIPW (Doubly Robust)

**Goal:** Add doubly robust estimation as an alternative path. This is the publishable
methodological contribution beyond what other PLS-SEM/NCA packages offer.

**Budget 2× the time of any other phase.** This is the largest and most complex phase.

### Tasks

- [x] **5.1 — Create `R/fssm_aipw.R`**
  - `fit_outcome_models(mu_Y, T_i, data, confounders)`:
    - Fit `m_0(Z) = E[mu_Y | T=0, Z]` and `m_1(Z) = E[mu_Y | T=1, Z]`
    - Default: weighted GLM (binomial or beta-regression) of mu_Y on confounders,
      fit separately within T=0 and T=1 groups
    - Allow user override via `outcome_model` argument:
      - `NULL` → auto-fit default GLM
      - A formula (e.g., `~ confounder1 * confounder2`) → use this formula for GLM
      - A pre-fit model object → use predictions from this model
      - A named list per predictor → different model per construct
    - Return: `list(m0 = fitted_model, m1 = fitted_model, predictions = list(m0_hat, m1_hat))`
  - `calculate_aipw_claims(membership, X_star, mu_Y, T_i, propensity, outcome_models)`:
    - Returns same shape as `calculate_all_claims()` — must be drop-in compatible
    - Implements AIPW estimator for δ (probabilistic sufficiency):
      ```
      δ_AIPW = (1/n) Σ { m1(Z) - m0(Z) + T(μY - m1(Z))/e(Z) - (1-T)(μY - m0(Z))/(1-e(Z)) }
      ```
    - Implements analogous augmented estimators for α and β:
      - α numerator: the "outcome" inside the sum is μ_S · μ_Y
      - β: the "outcome" is (1 - μ_S) · μ_Y
    - Computes influence-function-based standard errors:
      - IF(δ) for each observation → SE = sd(IF) / sqrt(n)
      - Store in the same `$se` slot as analytic SEs from Phase 3

- [x] **5.2 — Add `outcome_model` argument to `fssm()`**
  - Can be: NULL (auto-fit default GLM), formula, pre-fit model, or named list per predictor
  - Validate: if named list, names must match predictor names
  - Ignored when `method != "aipw"` (no warning, just unused)
  - Dispatch in the predictor loop: fit outcome models per construct
    (different construct → different treatment indicator → different models)

- [x] **5.3 — Wire AIPW into predictor loop**
  - In `fssm()`, inside the per-construct loop:
    ```r
    if (method == "aipw") {
      om <- fit_outcome_models(mu_Y, T_i, data, confounders)
      claims_list[[pred]] <- calculate_aipw_claims(
        membership = membership, X_star = X_star, mu_Y = mu_Y,
        treatment = T_i, propensity = w$propensity,
        outcome_models = om
      )
    } else {
      claims_list[[pred]] <- calculate_all_claims(membership, ..., weights = w$weights)
    }
    ```
  - Store outcome model objects in fssm result for diagnostics

- [x] **5.4 — AIPW-specific diagnostics**
  - Outcome model R² or deviance for both m_0 and m_1
  - Influence-function SE for each claim — populate `fssm_result$se` the same way
    analytic SEs do in Phase 3 (same interface, different computation)
  - Residual diagnostics for outcome models (optional: residual plots)
  - Cross-validation score if SuperLearner is used (future)
  - Add to `check_fssm()` output: new section "OUTCOME MODEL DIAGNOSTICS"
    printing R² for m_0 and m_1 per construct, and flagging poor fit (R² < 0.05)

- [x] **5.5 — Verify `bootstrap_fssm()` works with AIPW**
  - Bootstrap must re-fit outcome models within each replicate:
    1. Resample respondents
    2. Recompute construct scores
    3. Re-estimate propensity model
    4. Re-fit m_0 and m_1 outcome models on resampled data
    5. Recompute AIPW claims
  - BCa CIs from AIPW bootstrap should be tighter than from IPW alone
    (double robustness payoff — test this empirically on A1 data)
  - Handle: outcome model convergence failure in a replicate → count as failure,
    exclude from distribution

- [x] **5.6 — Tests for Phase 5** — 406/406 pass, 1 raking test skipped locally because `survey` is not installed
  - `test-aipw-claims.R`:
    - `calculate_aipw_claims()` returns same-shape list as `calculate_all_claims()`
    - All claims in [0, 1]
    - With correctly specified models, AIPW claims ≈ IPW claims (consistency check —
      difference should be small, not zero)
    - With misspecified propensity but correct outcome model, AIPW still reasonable
      (claims don't diverge wildly — this is the doubly robust property)
    - With misspecified outcome but correct propensity, AIPW still reasonable
    - IF-based SEs are positive and finite
    - IF-based SEs roughly consistent with bootstrap SEs (within factor of 2)
  - `test-aipw-integration.R`:
    - `fssm(..., method = "aipw")` runs end-to-end on A1/tam_data
    - `print.fssm()` displays `Estimand: ATE (doubly robust)`
    - `check_fssm()` displays outcome model diagnostics section
    - `fssm_result$se` populated with IF-based SEs
    - `bootstrap_fssm()` runs with AIPW method and produces CIs
    - Outcome model override (formula or pre-fit) works
    - Named list of outcome models per predictor works
  - All Phase 1 + 2 + 3 + 4 tests still pass

- [x] **5.7 — Documentation**
  - Roxygen2 for `fit_outcome_models`, `calculate_aipw_claims`
  - `fssm()` docs updated: `outcome_model` argument fully documented with examples
  - Vignette section: "Doubly Robust Estimation with AIPW"
    - Explain why AIPW changes the estimation path, not just weights
    - Show example comparing IPW vs AIPW claims on same data
    - Explain influence-function SEs and when they're preferable to bootstrap
  - `check_fssm()` docs updated for new outcome model diagnostics section

- [x] **5.8 — `devtools::check()` passes clean** — 0 errors, 0 warnings; 1 transient future-timestamp NOTE
- [x] **5.9 — Commit and tag: `CE-phase-5-complete`**

### Acceptance Criteria

- AIPW produces doubly robust claims through `fssm()`
- Standard errors available via influence functions in `$se`
- Default outcome model (GLM) works without user intervention
- User can supply custom outcome models (formula, model, named list)
- `bootstrap_fssm()` works with AIPW (re-fits outcome models per replicate)
- `check_fssm()` prints outcome model diagnostics
- All prior tests still pass

---

## Phase 6 — Dashboard Fixes

**Goal:** Fix the four-panel dashboard for publication readiness and Route B portability.

### Tasks

- [x] **6.1 — Fix IPMA bubble panel (top-left)**
  - Change bubble size from Performance (redundant with y-axis) to `NCA_d`
  - Update size legend accordingly (e.g., "NCA Effect Size: 0.2 / 0.4 / 0.6")
  - Keep necessity color encoding (blue/not) — it contributes nothing for A1
    (all predictors necessary) but will matter for datasets where some aren't
  - Document this in the plotting function's roxygen2

- [x] **6.2 — Fix dose-response panel (bottom-left)**
  - Evaluate faceting vs bold-on-hover vs sequential highlighting
  - If non-monotonicity detected (e.g., Emotional_Value bending down after
    μ_S ≈ 0.75), add annotation or visual flag
  - Reduce visual crowding for 5+ overlapping curves:
    - Option A: facet_wrap by predictor with shared axes
    - Option B: highlight one curve at a time, others in light grey
    - Option C: interactive plotly hover (if HTML output)
  - Choose the option that works best in static PDF (for the paper)

- [x] **6.3 — Fix NCA bottleneck panel (bottom-right)**
  - Move "Target = 85" annotation to avoid collision with y-axis tick label
  - Shorten to "T = 85" if horizontal space is tight
  - Ensure annotation is readable at typical figure widths (3.5" single column,
    7" full width)

- [x] **6.4 — Collapse duplicate legends**
  - Currently two "Construct" legends at bottom (one from dose-response, one from NCA)
  - Same five constructs, same colors → redundant
  - Use `patchwork::plot_layout(guides = "collect")` if using patchwork
  - Or `cowplot::get_legend()` + manual placement if using cowplot
  - Result: single shared "Construct" legend at bottom of figure

- [x] **6.5 — Route B portability**
  - Detect analytical route: check if `fssm_result` contains PLS-SEM Importance
    (Route A) or not (Route B / raw data)
  - If Route B (Importance is NA/missing):
    - Swap IPMA panel for NCA_d vs Performance scatter plot
    - No Importance axis, so x-axis becomes NCA_d, y-axis stays Performance
    - Bubble size can encode sample size or weight ESS
  - If Route A: show IPMA panel with NCA_d bubble size fix from 6.1
  - Graceful layout rebalancing: 2×2 grid preserved, just different top-left content
  - Test both routes render without error

- [x] **6.6 — Add estimand and method info to dashboard title/subtitle**
  - Display: "FSSM Dashboard — Estimand: ATO (overlap subpopulation)" or similar
  - Subtitle: "Method: ebal | ESS: 142 | Max |SMD|: 0.03"
  - Pull from `fssm_result$estimand`, `fssm_result$method`,
    `fssm_result$weight_diagnostics`

- [x] **6.7 — Optional: CI error bars on heatmap if `fssm_boot` available**
  - If `plot.fssm()` receives an `fssm_boot` object (or the fssm_result has `$boot`),
    add horizontal error bars to the heatmap cells
  - This makes the heatmap panel show point estimate + uncertainty in one view
  - If no bootstrap results available, heatmap renders as before (no error)

- [x] **6.8 — Tests for Phase 6** — 428/428 pass, 1 raking test skipped locally because `survey` is not installed
  - `test-dashboard.R`:
    - Dashboard renders without error for Route A (PLS-SEM) data
    - Dashboard renders without error for Route B (raw data) data
    - Dashboard renders for each weighting method (none, gps, binary, ipw,
      sipw, overlap, matching, ebal, cbps)
    - No duplicate legends in output (check that only one "Construct" guide exists)
    - IPMA panel absent for Route B, replaced by NCA_d vs Performance scatter
    - Estimand and method displayed in title/subtitle
    - CI error bars appear when fssm_boot provided, absent otherwise
    - Figure exports at standard widths (3.5", 7") without clipping
  - All Phase 1 + 2 + 3 + 4 + 5 tests still pass

- [x] **6.9 — `devtools::check()` passes clean** — 0 errors, 0 warnings; 1 transient future-timestamp NOTE
- [x] **6.10 — Commit and tag: `CE-phase-6-complete`**

### Acceptance Criteria

- Dashboard is publication-ready for A1 example
- Route B users get a working dashboard (no Importance-related errors)
- Single shared legend (no duplication)
- Estimand and method displayed on dashboard
- CI error bars shown when bootstrap results available
- Dose-response panel readable with 5+ predictors
- NCA bottleneck labels don't collide with axes

---

## Phase 7 — Kernel Mean Matching (KMM)

**Goal:** Add non-parametric distribution matching via kernel mean matching. KMM finds
weights that minimize the maximum mean discrepancy (MMD) between the weighted source
distribution and a target distribution in a reproducing kernel Hilbert space. This is
the only method that matches entire distributions without specifying moment conditions.

### Tasks

- [x] **7.1 — Implement `.weights_kmm()` helper in `R/fssm_weights_helpers.R`**
  - KMM solves the quadratic program:
    ```
    min_w  (1/n²) wᵀ K w  -  (2/nm) wᵀ κ
    s.t.   0 ≤ w_i ≤ B,   |Σ w_i - n| ≤ n·ε
    ```
    where K is the kernel matrix among treated/source cases, κ is the cross-kernel
    vector between source and target cases, B is the upper bound on individual weights.
  - Use RBF (Gaussian) kernel as default: `K(x,y) = exp(-||x-y||² / (2σ²))`
  - Bandwidth σ: default to median heuristic (`σ = median(pairwise distances)`)
  - QP solver: use `quadprog::solve.QP()` (already common in R ecosystem) or
    `kernlab::kmmd()` if available
  - Add `quadprog` to Suggests in DESCRIPTION
  - Returns contract-compliant list with `estimand = "ATE"` (distribution matching
    targets the full population)

- [x] **7.2 — Add KMM-specific arguments to dispatcher**
  - New optional arguments in `compute_fssm_weights()`:
    - `kernel = "rbf"` (future: "polynomial", "laplacian")
    - `bandwidth = "median"` (or numeric value)
    - `kmm_B = 1000` (upper bound on individual weights)
    - `kmm_epsilon = 0.01` (constraint tolerance)
  - These are ignored for all non-KMM methods

- [x] **7.3 — Wire KMM into dispatcher**
  - Add `"kmm"` to the `method` match.arg options
  - Uses binary treatment indicator like other balance methods: `T_i = 1{X_i >= T_X}`
  - KMM treats T=1 group as "source" and T=0 as "target" (or vice versa depending
    on estimand — document clearly)

- [x] **7.4 — KMM diagnostics**
  - MMD before and after weighting (this is KMM's native diagnostic, analogous to
    SMD for entropy balancing)
  - Kernel matrix condition number (flags numerical issues)
  - Weight distribution summary (KMM can produce very sparse weights)
  - Add MMD to `.common_diagnostics()` when method is KMM
  - Add to `check_fssm()` output: "MMD (pre/post-weighting): 0.42 → 0.003"

- [x] **7.5 — Verify bootstrap and positivity work with KMM**
  - `bootstrap_fssm()` must re-estimate kernel weights per replicate
  - `check_positivity()` should report kernel weight sparsity
    (what fraction of cases get near-zero weight)

- [x] **7.6 — Tests for Phase 7** — 460/460 pass, 1 survey test skipped locally because `survey` is not installed, 1 missing-quadprog branch skipped because `quadprog` is installed
  - `test-weights-kmm.R`:
    - KMM returns contract-compliant output
    - Weights are non-negative and sum approximately to n
    - MMD decreases after weighting (the whole point)
    - Bandwidth = "median" produces reasonable σ (not 0, not Inf)
    - Custom bandwidth works
    - Missing `quadprog` → informative error message
    - All-treated / all-control edge case → uniform fallback
    - Single confounder works
  - `test-integration-kmm.R`:
    - `fssm(..., method = "kmm")` runs end-to-end
    - `check_fssm()` prints MMD diagnostic
    - `bootstrap_fssm()` runs with KMM
    - Claims are in [0, 1] and differ from uniform
  - All prior tests still pass

- [x] **7.7 — Documentation**
  - Roxygen2 for KMM-specific arguments
  - Vignette section: "Non-parametric Distribution Matching with KMM"
    - Explain when KMM is preferable (complex covariate distributions where
      moment matching is insufficient)
    - Show MMD diagnostic interpretation
    - Compare KMM vs ebal on same data

- [x] **7.8 — `devtools::check()` passes clean** — 0 errors, 0 warnings; 1 transient future-timestamp NOTE
- [x] **7.9 — Commit and tag: `CE-phase-7-complete`**

### Acceptance Criteria

- KMM produces distribution-matched weights through `fssm()`
- MMD diagnostic available before/after weighting
- Median heuristic bandwidth works as default
- `bootstrap_fssm()` works with KMM
- QP solver fallback/error handling is robust
- All prior tests still pass

---

## Deferred (Not in CE Branch)

These are explicitly out of scope for the CE branch. Track for future work:

- [ ] **Per-construct confounders** — `confounders` as named list (different confounders
  per predictor). Real use case, but adds API surface. Phase 8 candidate.
- [ ] **`fssm_compare()` wrapper** — run multiple methods side-by-side and return
  tidy comparison. Syntactic sugar, not core machinery.
- [ ] **SuperLearner ensemble for AIPW outcome models** — add as optional enhancement
  after Phase 5 core works with GLM default.
- [ ] **Treatment binarization at custom cutoff** — someone might want a different
  cutoff for propensity than T_X. Hold the line: binarize at T_X. Otherwise
  estimand becomes ambiguous.
- [ ] **Membership function sensitivity as promoted core feature** — if
  `sensitivity_membership()` from Phase 3 proves useful, promote to full feature
  with sigmoid/step/custom options and dedicated vignette section.

---

## Progress Log

_Updated by agent after each session._

| Date | Phase | Tasks Completed | Notes |
|------|-------|-----------------|-------|
| 2026-05-14 | 1 | 1.1 – 1.8 | Phase 1 complete. Unified dispatcher, helpers, backward compat, 96 tests. |
| 2026-05-14 | 2 | 2.1 – 2.8 | Phase 2 complete. WeightIt integration, cobalt balance, 299 tests. |
| 2026-05-15 | 3 | 3.1 – 3.13 | Phase 3 complete. Bootstrap, BCa/percentile CIs, positivity, sensitivity, analytic SEs, 346 tests, `devtools::check()` OK; committed/tagged after moving repo out of OneDrive. |
| 2026-05-15 | 4 | 4.1 – 4.11 | Phase 4 complete. Survey raking/post-stratification, `population_margins`, `base_weights`, POP diagnostics, bootstrap support, 370 tests passing; `devtools::check()` 0 errors/0 warnings. |
| 2026-05-15 | 5 | 5.1 – 5.9 | Phase 5 complete. AIPW propensity/outcome path, IF SEs, outcome diagnostics, formula/named model overrides, bootstrap refit support, 406 tests passing; `devtools::check()` 0 errors/0 warnings. |
| 2026-05-15 | 6 | 6.1 – 6.10 | Phase 6 complete. Dashboard Route A/B handling, NCA_d bubbles, faceted dose response, shared legends, metadata subtitle, heatmap CIs, 428 tests passing; `devtools::check()` 0 errors/0 warnings. |
| 2026-05-18 | 7 | 7.1 – 7.9 | Phase 7 complete. KMM weights, MMD diagnostics, bootstrap/positivity support, docs, 460 tests passing; `devtools::check()` 0 errors/0 warnings. |
| 2026-05-19 | bugfix | NCA-safe | [x] NCA-safe wrapper: `R/fssm_nca_safe.R` (4 helpers), 3 call sites wrapped in `fssm.R`, `nca_errors`/`nca_warnings` output slots, 477 tests pass; `devtools::check()` 0 errors/0 warnings. |
