# FSSM integration tests

End-to-end smoke + comparison runs across both routes and weighting combinations. Not formal unit tests — they exercise the public API and dump everything to a log for inspection.

## How to run

From the package root:

```
Rscript tests/integration/run_all.R
```

Outputs:

- `tests/integration/out/run_<timestamp>.log` — full console capture (print/summary/check_fssm/check_assumptions_fssm/cases_fssm/case_summary_fssm/exceptions_fssm for every config + side-by-side comparisons)
- `tests/integration/out/figures/*.png` — one `plot_dashboard()` per config

## Matrix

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

## Settings

Defined in [00_setup.R](00_setup.R):

- `SEED = 2026`
- `NBOOT = 500` (seminr bootstrap reps)
- `NCA_REP = 1000` (NCA permutation reps)

## What to look for in the log

- **Route A vs B for same data**: B uses entropy-weighted composites instead of PLS outer weights. Performance scores and α/δ should differ but ordering of predictors usually stable.
- **No-confounder vs GPS vs binary**: α, δ shifts indicate sensitivity to weighting. Big swings → reconsider confounder choice or method.
- **Entropy vs equal indicator weighting** (B1 vs B4): equal is the simple-mean baseline. Differences quantify what entropy is doing.
- **Diagnostic flags**: `[FAIL]` / `[WARN]` lines in `check_assumptions_fssm` and `[!]` lines in `check_fssm` (red flags section).
