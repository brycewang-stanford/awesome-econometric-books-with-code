# Cunningham, *Causal Inference: The Mixtape* — in StatsPAI

Scott Cunningham, *Causal Inference: The Mixtape* (Yale University Press,
2021; [1st edition online](https://mixtape-1ed.netlify.app/)). The book's
own Stata code, chapter by chapter, re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18.

**Parity with Stata: 248 / 248 results identical.** The comparison covers
coefficients, standard errors, N, test statistics, synthetic-control weights,
RMSPEs and placebo p-values. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python ch06_regression_discontinuity.py     # or open notebooks/ch06_regression_discontinuity.ipynb
```

[`mixtape_data.py`](mixtape_data.py) loads the book's datasets from
[scunning1975/mixtape](https://github.com/scunning1975/mixtape), as the
book's `read_data` does, and caches them in `~/.cache/mixtape-data`. The
do-files read the same files, or a local copy if the global `$mixtape` points
to one.

## Chapters

| Ch. | Topic | Examples (the book's do-files) | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Probability and regression](ch02_probability_regression.py) | Yule's poverty regression; OLS simulation (illustration); regression anatomy / FWL | [ipynb](notebooks/ch02_probability_regression.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 3 | [Directed acyclic graphs](ch03_directed_acyclic_graphs.py) | Discrimination collider, movie-star collider (simulations) | [ipynb](notebooks/ch03_directed_acyclic_graphs.ipynb) | [do](stata/ch03.do) | simulation |
| 4 | [Potential outcomes](ch04_potential_outcomes.py) | Lady tasting tea; exact randomization inference; Thornton HIV | [ipynb](notebooks/ch04_potential_outcomes.ipynb) | [do](stata/ch04.do) | 5/5 ✅ |
| 5 | [Matching and subclassification](ch05_matching.py) | Titanic subclassification; training example; bias adjustment; NSW experiment; propensity score; IPW (normalized, trimmed); `teffects ipw` / `psmatch`; CEM | [ipynb](notebooks/ch05_matching.ipynb) | [do](stata/ch05.do) | 22/22 ✅ |
| 6 | [Regression discontinuity](ch06_regression_discontinuity.py) | Lee–Moretti–Butler (`lmb_1`–`lmb_6`); `rdplot`; `rdrobust`; `rddensity`; Hansen drunk driving: density and covariate balance | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 32/32 ✅ |
| 7 | [Instrumental variables](ch07_instrumental_variables.py) | Card (college proximity): OLS, first stage, 2SLS; judge fixed effects: OLS, first stage, 2SLS, JIVE | [ipynb](notebooks/ch07_instrumental_variables.ipynb) | [do](stata/ch07.do) | 12/12 ✅ |
| 8 | [Panel data](ch08_panel_data.py) | Sex workers' panel (sasp): pooled OLS, FE, demeaned OLS | [ipynb](notebooks/ch08_panel_data.ipynb) | [do](stata/ch08.do) | 3/3 ✅ |
| 9 | [Difference-in-differences](ch09_difference_in_differences.py) | Castle doctrine DD and event study; TWFE + Bacon decomposition; abortion DD and DDD | [ipynb](notebooks/ch09_difference_in_differences.ipynb) | [do](stata/ch09.do) | 100/100 ✅ |
| 10 | [Synthetic control](ch10_synthetic_control.py) | Texas prisons: weights, RMSPE, gaps; placebo RMSPE ratios for all states and the p-value | [ipynb](notebooks/ch10_synthetic_control.ipynb) | [do](stata/ch10.do) | 70/70 ✅ |

Stata packages used by the do-files: `rdrobust`, `rddensity`, `lpdensity`,
`percom`, `cem`, `jive` (st0108), `bacondecomp` and `synth`. Each do-file
installs what it needs.

## Where the StatsPAI code had to work around a difference

All 248 numbers match, but a few needed care, and the notebooks say so where
it happens:

| Example | What | How the script handles it |
|---|---|---|
| 7.2 JIVE | `sp.jive` keeps collinear regressors, so on the book's full control list it returns 0.160 instead of Stata's 0.162, with no warning | Drops `t6` and `judge_pre_8`, the columns Stata's `jive` drops; then identical |
| 7.2 first stage | Stata's `test` skips the omitted dummy; `sp.test` refuses it | Tests the identified dummies |
| 7.1, 7.2 | `sp.ivreg` lists the endogenous regressor last; `sp.iv` defaults to small-sample SEs | `small=False`; the do-file reorders `e(b)` |
| 9.4 abortion | `sp.regress` refuses zero analytic weights; Stata drops those rows | Drops the zero-weight row |
| 10.1 synth | `sp.synth` has no `mspeperiod()` | `treatment_time=1994` with explicit predictor windows |
| 10.2 placebos | `placebo=True` leaves the treated unit out of the placebo donor pools; the book keeps it | Fits each placebo state directly |

Two traps in the book's own code, not in StatsPAI: in Hansen's data
`bac1 >= 0.08` compares a float with a double, so the 909 drivers at exactly
0.080 are coded as under the limit (replicated and explained in Chapter 6);
the p-value of `ri.do` depends on how `gsort` orders ties, so Chapter 4
reports the exact 30/70.

StatsPAI issues found here are written up in
[StatsPAI问题汇总.md](../../StatsPAI问题汇总.md).
