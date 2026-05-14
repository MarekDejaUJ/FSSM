# FSSM Package — Causal Estimation (CE) Branch

## Project Overview

R package implementing the Fuzzy Subjective Structure Model (FSSM), extending
Necessary Condition Analysis (NCA) with fuzzy logic for four causal claims:
typical sufficiency (α), typical necessity (β), probabilistic sufficiency (δ),
probabilistic necessity (ε).

## Active Work

The CE branch adds a unified causal estimation weighting system with 10+ methods
(IPW, SIPW, overlap, matching, entropy balancing, CBPS, AIPW, raking, post-stratification).

**Current plan and task tracking:** Read `PLAN.md` in the project root before
starting any implementation work. Update checkboxes after completing tasks.

## Branch Rule

All CE work happens on the `CE` branch. Never commit to `main`.

## Development Commands

```bash
Rscript -e "devtools::check(error_on = 'warning')"   # Full check
Rscript -e "devtools::test()"                          # Run tests
Rscript -e "devtools::test(filter = 'weights')"        # Specific tests
Rscript -e "devtools::document()"                      # Rebuild docs
```

## Coding Standards

- tidyverse style: snake_case, 2-space indent, `<-` for assignment
- All exported functions: full roxygen2 with `@param`, `@return`, `@export`
- Internal helpers prefixed with `.` (e.g., `.weights_gps`)
- Suggests packages: guard with `requireNamespace("pkg", quietly = TRUE)`
- Commit messages: conventional commits (`feat(weights):`, `fix(dashboard):`, etc.)

## Key Validation Data (A1 Worked Example)

20-case dataset: Information Culture → Information Empowerment.

- Adoption_Intention: α=0.82, β=0.98, δ=0.34, ε=0.51
- Compatibility: α=0.66, β=0.98, δ=0.16, ε=0.49

Use these to verify Phase 1 refactoring produces identical results.

## Custom Agent

Use `@agent-fssm-ce` or `claude --agent fssm-ce` for the full CE implementation
agent with specialized behavioral rules and decision-making guidelines.
