# PLAN.md — CE Branch Implementation Roadmap

## Overview

Five phases, shipped as independent PRs. Each phase is independently useful and
testable. **Do not skip phases or reorder.** Phase 1 de-risks everything; Phase 2
delivers 80% of the value; Phase 4 is the publishable contribution.

**Current status:** Phase 2 — Complete, tagged `CE-phase-2-complete`

---

## Phase 1 — Refactor (No New Methods)

**Goal:** Build the unified dispatcher, migrate existing GPS and binary code into the
new contract. Zero behavior change — all existing tests must pass byte-identical.

**This is the de-risking step.** If this breaks anything, stop and fix before proceeding.

### Tasks

- [x] **1.1 — Create branch and scaffold**
  - `git checkout -b CE`
  - Read existing `R/fssm.R`, `R/calculate_gps_weights.R`, `R/calculate_binary_weights.R`
  - Understand current `weighting = c("gps", "binary")` dispatch logic
  - Map where weights are consumed in the predictor loop

- [x] **1.2 — Create `R/fssm_weights.R` with `compute_fssm_weights()`**
  - Implement the unified dispatcher function signature:
    ```r
    compute_fssm_weights(X_star, T_X, data, confounders, method, estimand,
                          trim, stabilize, outcome_model, population_margins)
    ```
  - `method` accepts: `"none", "gps", "ipw", "sipw", "binary", "overlap",
    "matching", "ebal", "cbps", "aipw", "raking", "poststrat"`
  - For Phase 1, only `"none"`, `"gps"`, and `"binary"` are implemented;
    others → `stop("Method '...' available in a future version")`
  - `confounders = NULL` or `length(confounders) == 0` → uniform weights
  - Return shape matches the contract in SKILL.md

- [x] **1.3 — Create `R/fssm_weights_helpers.R`**
  - Move existing GPS logic into `.weights_gps()` returning contract shape
  - Move existing binary IPW logic into `.weights_binary_ipw()` returning contract shape
  - Add `.uniform_weights(n)` helper
  - Add `.trim_weights(weights, quantiles)` helper
  - Add `.common_diagnostics(weights, T_i, data, confounders)` — ESS, ESS ratio,
    weight CV, max-to-mean ratio (skip cobalt SMD for now)

- [x] **1.4 — Wire dispatcher into `fssm()`**
  - In `fssm()`, replace the old `if (weighting == "gps") ... else ...` block with
    a single call to `compute_fssm_weights()`
  - Add `method` argument to `fssm()` (alongside deprecated `weighting`)
  - If user passes `weighting = "gps"`, map to `method = "gps"` + `.Deprecated()`
  - If user passes `weighting = "binary"`, map to `method = "binary"` + `.Deprecated()`

- [x] **1.5 — Add `estimand` to fssm output object**
  - The fssm result list gets a new `$estimand` field (character)
  - `print.fssm()` displays one new line: `Estimand: ATE` (or ATT/ATO/POP/NA)
  - `check_fssm()` references estimand in its output header
    *(via `summary.fssm()` header; `check_fssm()` already shows method)*

- [x] **1.6 — Tests for Phase 1**
  - `test-weights-dispatch.R`:
    - `compute_fssm_weights(..., method = "none")` returns uniform
    - `compute_fssm_weights(..., method = "gps")` returns same as old `calculate_gps_weights()`
    - `compute_fssm_weights(..., method = "binary")` returns same as old `calculate_binary_weights()`
    - `confounders = NULL` → uniform regardless of method
    - Return list has all required components (weights, method, estimand, propensity, diagnostics)
  - `test-backward-compat.R`:
    - `fssm(..., weighting = "gps")` produces identical output to pre-refactor
    - `fssm(..., weighting = "binary")` produces identical output to pre-refactor
    - Deprecation warning is issued
  - Run A1 worked example, compare all four claims to known values (α, β, δ, ε)
  - **Result: 96 / 96 tests pass.**

- [x] **1.7 — `devtools::check()` passes clean**
  - 0 errors, 0 warnings, 6 minor pre-existing notes.
- [x] **1.8 — Commit and tag: `CE-phase-1-complete`**

### Acceptance Criteria

- All pre-existing tests pass with zero changes
- A1 worked example produces identical claim values
- `print.fssm()` shows estimand
- `weighting` argument still works with deprecation warning

---

## Phase 2 — WeightIt Methods

**Goal:** Add sipw, overlap, matching, ebal, cbps via WeightIt. Add cobalt balance
diagnostics. This phase delivers 80% of the methodological value.

### Tasks

- [x] **2.1 — Add WeightIt and cobalt to DESCRIPTION Suggests**
  - `Suggests: WeightIt (>= 1.0.0), cobalt (>= 4.0.0)`
  - Verify both install cleanly: `install.packages(c("WeightIt", "cobalt"))`

- [x] **2.2 — Implement `.weights_weightit()` helper**
  - Single helper that handles ipw, sipw, overlap, matching, ebal, cbps
  - Maps FSSM method names to WeightIt's `method` and `estimand` args:
    - `ipw` → `method = "glm", estimand = "ATE"`
    - `sipw` → `method = "glm", estimand = "ATE", stabilize = TRUE`
    - `overlap` → `method = "glm", estimand = "ATO"`
    - `matching` → `method = "glm", estimand = "ATT"`
    - `ebal` → `method = "ebal", estimand = user-supplied (ATE or ATT)`
    - `cbps` → `method = "cbps", estimand = "ATE"`
    - *(WeightIt 1.7+ renamed `"ps"` to `"glm"`; semantics unchanged.)*
  - `requireNamespace("WeightIt")` guard with informative error
  - Returns contract-compliant list with graceful uniform fallback

- [x] **2.3 — Wire new methods into dispatcher**
  - Unlock ipw, sipw, overlap, matching, ebal, cbps in `compute_fssm_weights()`
  - All use the binary treatment indicator `T_i = as.integer(X_star >= T_X)`
  - `binary` stays on legacy implementation (byte-identical backward compat)

- [x] **2.4 — Implement cobalt-based balance diagnostics**
  - New `.balance_diagnostics(W, fml, data)` helper using `cobalt::bal.tab()`
  - Only run for WeightIt-backed methods (binary/gps/none skip naturally)
  - Stores: `balance_smd_unweighted`, `balance_smd_weighted`, `max_smd`,
    `balance_table` (the cobalt Balance data frame)
  - Degrades gracefully to NA/NULL if cobalt isn't installed

- [x] **2.5 — Update `check_fssm()` for balance methods**
  - New "2b. COVARIATE BALANCE (max |SMD|, post-weighting)" section
  - Prints per-construct unweighted vs weighted max |SMD|
  - Flags if any `|SMD| > 0.10` after weighting
  - Existing ESS/R² block (section 2) unchanged

- [x] **2.6 — Tests for Phase 2**
  - `test-weights-weightit.R` (10 tests):
    - Each of the 6 methods returns contract-compliant output
    - ESS is computed and < n (weights are non-uniform)
    - `method = "overlap"` → `estimand == "ATO"`
    - `method = "matching"` → `estimand == "ATT"`
    - `method = "ebal", estimand = "ATT"` works
    - glm-family methods expose propensity; ebal does not
    - All-treated/all-control falls back to uniform with warning
    - Single confounder works for every method
  - `test-weights-balance.R` (6 tests):
    - Balance diagnostics populated for all WeightIt methods
    - After ebal, max |SMD| < 1e-3 (exact moment balance)
    - Overlap / IPW weighted SMDs <= unweighted SMDs
    - `.balance_diagnostics` degrades gracefully without cobalt
  - `test-integration-methods.R` (5 tests):
    - `fssm()` runs end-to-end with every Phase 2 method on tam_data
    - All four fuzzy claims finite and in [0, 1]
    - Claims differ from uniform-weighted (weights are doing real work)
    - Estimand on the fssm object matches the method
    - `check_fssm()` prints the SMD section
  - **Result: 299 / 299 tests pass.**

- [x] **2.7 — `devtools::check()` passes clean**
  - 0 errors, 0 warnings, 6 minor pre-existing notes.
- [x] **2.8 — Commit and tag: `CE-phase-2-complete`**

### Acceptance Criteria

- 6 new methods work end-to-end through `fssm()`
- `check_fssm()` prints SMD tables for balance methods
- WeightIt/cobalt only loaded when needed (Suggests, not Imports)
- All Phase 1 tests still pass

---

## Phase 3 — Survey Methods

**Goal:** Add raking and post-stratification. New argument `population_margins`.

### Tasks

- [ ] **3.1 — Add survey to DESCRIPTION Suggests**
  - `Suggests: ..., survey (>= 4.0)`

- [ ] **3.2 — Implement `.weights_raking()` helper**
  - Uses `survey::svydesign()` + `survey::rake()`
  - Accepts `population_margins` as a list with `$sample` and `$population` components
  - Returns contract-compliant list with `estimand = "POP"`

- [ ] **3.3 — Implement `.weights_poststrat()` helper**
  - Uses `survey::postStratify()` or manual strata weighting
  - Returns contract-compliant list with `estimand = "POP"`

- [ ] **3.4 — Add `population_margins` argument to `fssm()`**
  - Validate: required when `method %in% c("raking", "poststrat")`, ignored otherwise
  - Clear error message if missing

- [ ] **3.5 — Update `print.fssm()` for survey methods**
  - Display: `Estimand: POP (raked to: Role, Discipline)` — list the margin variables

- [ ] **3.6 — Document that raking targets population description, not causal inference**
  - In roxygen2 docs, in vignette, and in `print.fssm()` note
  - The four claims under raking are population averages, not ATEs

- [ ] **3.7 — Support `base_weights` argument**
  - For combining raking (population weights) with causal adjustment (ebal/ipw)
  - WeightIt supports `s.weights` for this — pass through
  - This enables: rake first for population representativeness, then ebal for confounding

- [ ] **3.8 — Tests for Phase 3**
  - `test-weights-survey.R`:
    - Raking with known margins produces expected weighted proportions
    - Post-stratification with known strata produces expected weights
    - `population_margins = NULL` with `method = "raking"` → informative error
    - Combined raking + ebal via `base_weights` produces weights that satisfy
      both margin constraints and covariate balance
  - Integration test with `fssm()` for both raking and poststrat

- [ ] **3.9 — `devtools::check()` passes clean**
- [ ] **3.10 — Commit and tag: `CE-phase-3-complete`**

### Acceptance Criteria

- Raking and post-stratification work end-to-end
- Documentation clearly distinguishes POP estimand from ATE/ATT/ATO
- `base_weights` enables combined survey + causal adjustment
- All prior tests still pass

---

## Phase 4 — AIPW (Doubly Robust)

**Goal:** Add doubly robust estimation as an alternative path. This is the publishable
methodological contribution beyond what other PLS-SEM/NCA packages offer.

**Budget 2× the time of any other phase.** This is the largest and most complex phase.

### Tasks

- [ ] **4.1 — Create `R/fssm_aipw.R`**
  - `fit_outcome_models(mu_Y, T_i, data, confounders)`:
    - Fit `m_0(Z) = E[mu_Y | T=0, Z]` and `m_1(Z) = E[mu_Y | T=1, Z]`
    - Default: weighted GLM (binomial or beta-regression) of mu_Y on confounders
    - Allow user override via `outcome_model` argument (pre-fit model or formula)
  - `calculate_aipw_claims(membership, X_star, mu_Y, T_i, propensity, outcome_models)`:
    - Returns same shape as `calculate_all_claims()`
    - Implements AIPW estimator for δ (probabilistic sufficiency):
      ```
      δ_AIPW = (1/n) Σ { m1(Z) - m0(Z) + T(μY - m1(Z))/e(Z) - (1-T)(μY - m0(Z))/(1-e(Z)) }
      ```
    - Implements analogous augmented estimators for α and β:
      - α numerator: outcome is μ_S · μ_Y
      - β: outcome is (1 - μ_S) · μ_Y
    - Computes influence-function-based standard errors

- [ ] **4.2 — Add `outcome_model` argument to `fssm()`**
  - Can be: NULL (auto-fit default GLM), formula, pre-fit model, or named list per predictor
  - Validate and dispatch in the predictor loop

- [ ] **4.3 — Wire AIPW into predictor loop**
  - If `method == "aipw"`, call `calculate_aipw_claims()` instead of `calculate_all_claims()`
  - Store outcome model diagnostics in fssm result

- [ ] **4.4 — AIPW-specific diagnostics**
  - Outcome model R² or deviance for both m_0 and m_1
  - Influence-function SE for each claim
  - Cross-validation score if SuperLearner is used
  - Add to `check_fssm()` output

- [ ] **4.5 — Tests for Phase 4**
  - `test-aipw-claims.R`:
    - `calculate_aipw_claims()` returns same-shape list as `calculate_all_claims()`
    - All claims in [0, 1]
    - With correctly specified models, AIPW claims ≈ IPW claims (consistency check)
    - With misspecified propensity but correct outcome model, AIPW still reasonable
    - With misspecified outcome but correct propensity, AIPW still reasonable
  - `test-aipw-integration.R`:
    - `fssm(..., method = "aipw")` runs end-to-end on A1 data
    - `print.fssm()` displays `Estimand: ATE (doubly robust)`
    - `check_fssm()` displays outcome model diagnostics

- [ ] **4.6 — Documentation**
  - Roxygen2 for all new functions
  - Vignette section explaining AIPW in FSSM context
  - Document that AIPW changes the estimation path, not just weights

- [ ] **4.7 — `devtools::check()` passes clean**
- [ ] **4.8 — Commit and tag: `CE-phase-4-complete`**

### Acceptance Criteria

- AIPW produces doubly robust claims through `fssm()`
- Standard errors available via influence functions
- Default outcome model (GLM) works without user intervention
- User can supply custom outcome models
- All prior tests still pass

---

## Phase 5 — Dashboard Fixes

**Goal:** Fix the four-panel dashboard for publication readiness and Route B portability.

### Tasks

- [ ] **5.1 — Fix IPMA bubble panel (top-left)**
  - Change bubble size from Performance (redundant with y-axis) to `NCA_d`
  - Update size legend accordingly
  - Keep necessity color encoding (blue/not) but document it works for datasets
    where some predictors aren't necessary

- [ ] **5.2 — Fix dose-response panel (bottom-left)**
  - Evaluate faceting vs bold-on-hover vs sequential highlighting
  - If non-monotonicity detected (e.g., curve bends down), add annotation
  - Reduce visual crowding for 5+ overlapping curves

- [ ] **5.3 — Fix NCA bottleneck panel (bottom-right)**
  - Move "Target = 85" label to avoid collision with y-axis tick
  - Shorten to "T = 85" if space is tight

- [ ] **5.4 — Collapse duplicate legends**
  - Use `patchwork::plot_layout(guides = "collect")` or equivalent
  - Single shared "Construct" legend at bottom

- [ ] **5.5 — Route B portability**
  - Detect analytical route (PLS-SEM vs raw data)
  - If Route B (no Importance): swap IPMA panel for NCA_d vs Performance scatter
  - If Route A: show IPMA panel as current (with NCA_d bubble size fix)
  - Graceful layout rebalancing when a panel is swapped

- [ ] **5.6 — Add estimand to dashboard title/subtitle**
  - Display: "FSSM Dashboard — Estimand: ATO (overlap subpopulation)" or similar

- [ ] **5.7 — Add new weighting method display**
  - Show method and key diagnostics (ESS, max |SMD|) in a text annotation
    or subtitle on the dashboard

- [ ] **5.8 — Tests for Phase 5**
  - `test-dashboard.R`:
    - Dashboard renders without error for Route A (PLS-SEM) data
    - Dashboard renders without error for Route B (raw data) data
    - Dashboard renders for each weighting method
    - No duplicate legends in output
    - IPMA panel absent for Route B, replaced by alternative

- [ ] **5.9 — `devtools::check()` passes clean**
- [ ] **5.10 — Commit and tag: `CE-phase-5-complete`**

### Acceptance Criteria

- Dashboard is publication-ready for A1 example
- Route B users get a working dashboard (no Importance-related errors)
- Single shared legend
- Estimand and method displayed on dashboard

---

## Deferred (Not in CE Branch)

These are explicitly out of scope for the CE branch. Track for future work:

- [ ] **Kernel Mean Matching (KMM)** — defer unless reviewer requests it
- [ ] **Per-construct confounders** — `confounders` as named list (different confounders
  per predictor). Real use case, but adds API surface. Phase 6 candidate.
- [ ] **`fssm_compare()` wrapper** — run multiple methods side-by-side and return
  tidy comparison. Syntactic sugar, not core machinery.
- [ ] **SuperLearner ensemble for AIPW outcome models** — add as optional enhancement
  after Phase 4 core works with GLM default.
- [ ] **Treatment binarization at custom cutoff** — someone might want a different
  cutoff for propensity than T_X. Hold the line: binarize at T_X. Otherwise
  estimand becomes ambiguous.

---

## Progress Log

_Updated by agent after each session._

| Date | Phase | Tasks Completed | Notes |
|------|-------|-----------------|-------|
| 2026-05-14 | 1 | 1.1 – 1.8 | Phase 1 complete. Added `compute_fssm_weights()` unified dispatcher in `R/fssm_weights.R` plus internal helpers (`.weights_uniform`, `.weights_gps`, `.weights_binary_ipw`, `.trim_weights`, `.augment_common_diagnostics`) in new `R/fssm_weights_helpers.R`. Wired into `fssm()` with new `method` arg; legacy `weighting` arg now emits `.Deprecated()` and maps to `method`. Added `$estimand` to fssm output and a corresponding line in `print.fssm()` / `summary.fssm()`. Set up `tests/testthat/` infrastructure with 96 passing tests covering dispatch, helpers, and backward compat. Baseline R CMD check cleanup also included (added NCA install, dropped orphan VignetteBuilder, escaped markdown brackets, documented `tam_data` & `fssm_sim_data`). `devtools::check()` passes with 0 errors, 0 warnings. |
| 2026-05-14 | 2 | 2.1 – 2.8 | Phase 2 complete. Added `WeightIt` and `cobalt` to Suggests. New `.weights_weightit()` helper (in `R/fssm_weights_helpers.R`) covers `ipw`, `sipw`, `overlap`, `matching`, `ebal`, `cbps` — single function dispatched by `.weightit_spec()` that maps FSSM method names to WeightIt's `method`+`estimand`+`stabilize` triple. Wired into `compute_fssm_weights()`. `binary` kept on the legacy in-house path to preserve byte-identical backward compatibility. Added `.balance_diagnostics()` helper that runs `cobalt::bal.tab()` and surfaces `balance_smd_unweighted`, `balance_smd_weighted`, `max_smd`, and the raw cobalt Balance table on every WeightIt-backed run. `check_fssm()` gained a new section 2b printing per-construct max |SMD| pre/post-weighting and flagging values >0.10. `fssm()` gained an `estimand` argument (only consulted for `ebal`). Test suite grew from 96 to 299 tests (test-weights-weightit, test-weights-balance, test-integration-methods; ipw alias / Phase 2-stub tests retired). `devtools::check()` passes 0 errors, 0 warnings. |
