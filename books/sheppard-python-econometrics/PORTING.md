# Porting plan: Sheppard, *Introduction to Python for Econometrics, Statistics and Data Analysis*, 5th ed.

Status: done (2026-12-08, StatsPAI 1.47.0): 6 chapter scripts (Chapters 16, 18, 19, 21, 22, 31),
59 results checked against Stata 18, 57 ✅ · 1 ⚠️ · 1 ❌ (see README.md and parity/PARITY.md).

## Scope

- Book's code: [`original/code_from_notes/`](original/code_from_notes/), the author's archive, one
  file per chapter (`pandas_basic.py` = Ch. 16, `custom_functions_and_modules_basic.py` = 18,
  `probability_and_statistics_functions_basic.py` = 19, `statsmodels_basic.py` = 21,
  `optimization_basic.py` = 22, `examples_basic.py` = 31), and the Chapter 31 notebooks in
  [`original/examples/`](original/examples/).
- Data module: [`pye_data.py`](pye_data.py) (the notes' FTSE, Fama-French, NSW and state GDP files,
  statsmodels' `statecrime`, `star98`, `sunspots` at v0.14.4; fixed-seed draws for Chapters 19 and
  22). Helpers: [`pyefit.py`](pyefit.py). Stata: [`stata/pye_setup.do`](stata/pye_setup.do),
  `pnum.ado`, `pbse.ado`.
- Ported: the examples that compute a statistical or econometric result Stata can reproduce
  (summary statistics, t-test, OLS and robust covariances, GLM, seasonal ARIMA, rank correlations,
  NLLS, GJR-GARCH, Fama-MacBeth, GMM).
- Not ported: the chapters on Python itself (1–15, 17, 20, 23–30, 32) and the parts listed under
  "Not covered" in README.md, each with its reason.

## Decisions

- Unseeded `randn` draws in the notes: replaced by NumPy `default_rng` draws with fixed seeds,
  written to CSV for Stata.
- §16.6 t-statistic: the notes subtract the two variances (an error); Welch's test is compared and
  the notes' number printed.
- §18.3 `olsnw`: applied to the S1V1 portfolio of Chapter 31 (the notes use random data).
- Spearman p-value: compared with Stata's `r(p_tdist)`, the convention of `scipy` and `sp.spearman`.
- No new StatsPAI API; missing features are recorded in the problem report.
