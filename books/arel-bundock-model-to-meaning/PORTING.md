# Porting plan: Arel-Bundock, *Model to Meaning* (2026)

Status: **done** (2026-12-08). 10 scripts (ch04–ch12, ch14), 132 results compared with Stata 18:
124 ✅ · 1 ⚠️ · 7 ❌ · 0 🎲. Tested with StatsPAI 1.48.0 (1.49.0 changes nothing used here). See the book README.

## Scope

- Book's code: the R script of each chapter from the archive the author publishes
  (`model_to_meaning_r_scripts.zip`, `vincentarelbundock/marginaleffects` at commit `9f1e266`),
  and the Python code printed on the chapter pages that have any (who, framework, hypothesis,
  predictions, comparisons, gcomputation, experiments, interactions, python). Both are saved by
  `tools/fetch_original.py` in `original/r/` and `original/python/`. The book's Quarto sources
  are not public.
- Data: the CSV copies of the book's Parquet files in `website/data/` of the same commit, and
  `palmerpenguins::penguins` from Rdatasets (pinned). `m2m_data.read()` restores the factor
  levels the CSV files lose.
- Simulations (Chapter 7's million logistic draws, Chapter 14's small linear model): drawn once
  with NumPy in `m2m_data.py`; `python m2m_data.py` writes them as CSV for the do-files.
- The book is about `marginaleffects`. StatsPAI 1.48.0 has `sp.predictions`,
  `sp.avg_predictions`, `sp.comparisons`, `sp.avg_comparisons`, `sp.slopes`, `sp.avg_slopes`,
  `sp.hypotheses` and `sp.adjust_pvalues`. The Stata reference is `margins` (`at()`, `over()`,
  `dydx()`, `post`) followed by `lincom` / `nlcom`.

## Coverage

| Ch. | Book | Ids | Result |
|---|---|---|---|
| 1–3 | who, challenge, framework: no estimates (Titanic loading, `datagrid` demos on R random draws) | — | not ported |
| 4 | `hypotheses()`: null values, linear and non-linear functions, reference / sequential, Holm | `sec4_*` | 8 ✅ |
| 5 | `predictions()` / `avg_predictions()`: fitted, grids, mean and balanced grids, `by`, counterfactual, cluster, tests | `sec5_*` | 23 ✅ |
| 6 | `comparisons()`: difference, ratio, lift, lnor, numeric changes (1, 5, sd, range, iqr, minmax), cross, grids, `by`, ATT, penguins | `sec6_*` | 23 ✅ · 4 ❌ |
| 7 | `slopes()`: simulated logit, Thornton cubic, `by`, cluster, test | `sec7_*` | 11 ✅ |
| 8 | G-computation on the lottery data: unit, means, ATE / ATT / ATU, CATE | `sec8_*` | 8 ✅ |
| 9 | Experiments: difference in means, Lin's estimator (HC2), 2×2 factorial | `sec9_*` | 10 ✅ |
| 10 | Interactions (four data sets) and polynomials | `sec10_*` | 27 ✅ |
| 11 | Ordered probit on `affairs`: grids, averages, `by`, collapsed outcomes, comparisons | `sec11_*` | 6 ✅ · 1 ❌ |
| 12 | `glmmTMB` mixed logit (random intercept and gender slope by state), predictions | `sec12_*` | 1 ⚠️ · 2 ❌ |
| 13 | Machine learning (tidymodels / mlr3 / xgboost) | — | not covered |
| 14 | Delta method by hand, HC0 sandwich; bootstrap, simulation, conformal (Python only) | `sec14_*` | 8 ✅ |

## Pitfalls met

- Factor order: StatsPAI lists categorical terms first; the do-files write `i.agecat` first so
  that positional matching lines up.
- A single `margins` result is posted as `_cons`, which `compare.py` sets aside as a constant:
  `prow` writes it under its own name.
- `margins, dydx(i.x) over()` posts the base level first: `pex ..., eq(1.x)`.
- marginaleffects' `"sd"`, `"iqr"`, `"minmax"` use the estimation sample (mean ± sd/2, R type-7
  quartiles, range); the do-file builds the two `at()` profiles from it.
- Stata's `melogit` does not find the maximum of the Chapter 12 likelihood on its own (the two
  state effects are almost perfectly correlated): the do-file starts it at the logit
  coefficients and the book's variance components; `sp.melogit` needs `tol=1e-12,
  maxiter=5000` to reach the same maximum.

## Not covered

- `vcov = "HC3"` after a logit; `inferences()` (bootstrap, simulation, conformal CV+ and softmax
  sets); equivalence tests (`equivalence =`); `hypothesis = ~ ...` formulas (written out instead);
  `cross = TRUE` and `comparison = "lift"` (computed from predictions); specific and sequential
  factor contrasts; `datagrid()` (built with pandas).
- Chapter 12: `avg_comparisons()` after the mixed model; the Bayesian model (`brms`) and the
  poststratification of its draws (12.3–12.4).
- Chapter 13 (machine learning).
- Pictures are drawn with matplotlib where they help; they are not compared.
