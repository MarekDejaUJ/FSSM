# FSSM Package — Causal Estimation (CE) Branch

## Project Overview

R package implementing the Fuzzy Subjective Structure Model (FSSM), extending
Necessary Condition Analysis (NCA) with fuzzy logic for four causal claims:
typical sufficiency (α), typical necessity (β), probabilistic sufficiency (δ),
probabilistic necessity (ε).

## Active Work

The CE branch adds:
- **Phase 1–2 (done):** Unified weighting dispatcher with 10+ methods (IPW, SIPW,
  overlap, matching, entropy balancing, CBPS) via WeightIt, cobalt balance diagnostics.
- **Phase 3 (next):** Bootstrap CIs (BCa), joint claim distributions, positivity
  diagnostics, threshold sensitivity analysis, analytic SEs. This makes the package
  simulation-ready — the simulation study will install FSSM and call these functions.
- **Phase 4–6 (later):** Survey methods, AIPW (doubly robust), dashboard fixes.

**Current plan and task tracking:** Read `PLAN.md` before starting work. Update
checkboxes after completing tasks.

## Branch Rule

All CE work happens on the `CE` branch. Never commit to `main`.

## Development Commands

```bash
Rscript -e "devtools::check(error_on = 'warning')"   # Full check
Rscript -e "devtools::test()"                          # Run tests
Rscript -e "devtools::test(filter = 'bootstrap')"      # Specific tests
Rscript -e "devtools::document()"                      # Rebuild docs
```

## Coding Standards

- tidyverse style: snake_case, 2-space indent, `<-` for assignment
- All exported functions: full roxygen2 with `@param`, `@return`, `@export`
- Internal helpers prefixed with `.` (e.g., `.bca_ci`, `.single_boot_rep`)
- Suggests packages: guard with `requireNamespace("pkg", quietly = TRUE)`
- Commit messages: conventional commits (`feat(bootstrap):`, `feat(positivity):`, etc.)

## Key Validation Data (A1 Worked Example)

20-case dataset: Information Culture → Information Empowerment.

- Adoption_Intention: α=0.82, β=0.98, δ=0.34, ε=0.51
- Compatibility: α=0.66, β=0.98, δ=0.16, ε=0.49

Use these to verify refactoring produces identical results and that bootstrap CIs
contain these point estimates.

## Custom Agent

Use `@agent-fssm-ce` or `claude --agent fssm-ce` for the full CE implementation
agent with behavioral rules, bootstrap guidance, and decision-making guidelines.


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