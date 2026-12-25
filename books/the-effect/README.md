# Huntington-Klein, *The Effect* (2nd ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of The Effect" width="180" align="right">

Nick Huntington-Klein, *The Effect: An Introduction to Research Design and
Causality*, 2nd edition (Chapman & Hall, 2025),
[free online](https://theeffectbook.net/). Every chapter that prints Stata
code (4 and 13–21) is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.64.0): all 144 results identical**, one of them
with R instead of Stata (below).
Compared: coefficients, standard errors, N, test statistics, `margins`,
matching and weighting estimators, `rdrobust` and `rddensity` output,
sensitivity bounds (`sensemakr`, Mantel–Haenszel) and the summaries of the
simulations. Full report: [`parity/PARITY.md`](parity/PARITY.md).

In Chapter 14 the regression after coarsened exact matching is compared with
R's `lm` ([`r/ch14.R`](r/ch14.R)): with `iweight` Stata cuts the sum of the
weights to an integer and reports N = 5,125 for 5,126 rows. Its coefficients
and standard errors are the same.

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python effect_data.py                     # downloads the causaldata files and makes the random draws
python ch14_matching.py                   # or open notebooks/ch14_matching.ipynb
```

[`effect_data.py`](effect_data.py) downloads the author's
[causaldata](https://github.com/NickCH-K/causaldata) `.dta` files into
`~/.cache/effect-data` (or `$EFFECT_CACHE`). Stata's and NumPy's random
generators differ, so the simulations of Chapters 15 and 17 draw their numbers
once, with fixed seeds, into CSV files that both programs read. The book uses
`set seed`, so its simulation numbers differ from these. The do-files in
[`stata/`](stata/) read the same folder; they need `cem`, `ebalance`,
`reghdfe`, `ftools`, `ivreghdfe`, `ivreg2`, `ranktest`, `rdrobust`,
`rddensity`, `lpdensity`, `sensemakr`, `psmatch2` and `rmhbounds`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [Describing relationships](ch04_describing_relationships.py) | [ipynb](notebooks/ch04_describing_relationships.ipynb) | [do](stata/ch04.do) | 15/15 ✅ |
| 13 | [Regression](ch13_regression.py) (polynomials, interactions, logit margins, HC3, Newey–West, clusters, weights) | [ipynb](notebooks/ch13_regression.ipynb) | [do](stata/ch13.do) | 15/15 ✅ |
| 14 | [Matching](ch14_matching.py) (Mahalanobis, CEM, entropy balancing, IPW, IPWRA) | [ipynb](notebooks/ch14_matching.ipynb) | [do](stata/ch14.do) | 12/12 ✅ |
| 15 | [Simulation](ch15_simulation.py) (bias, power, a new estimator, bootstrap) | [ipynb](notebooks/ch15_simulation.ipynb) | [do](stata/ch15.do) | 18/18 ✅ |
| 16 | [Fixed effects](ch16_fixed_effects.py) | [ipynb](notebooks/ch16_fixed_effects.ipynb) | [do](stata/ch16.do) | 5/5 ✅ |
| 17 | [Event studies](ch17_event_studies.py) | [ipynb](notebooks/ch17_event_studies.ipynb) | [do](stata/ch17.do) | 5/5 ✅ |
| 18 | [Difference-in-differences](ch18_difference_in_differences.py) | [ipynb](notebooks/ch18_difference_in_differences.ipynb) | [do](stata/ch18.do) | 4/4 ✅ |
| 19 | [Instrumental variables](ch19_instrumental_variables.py) | [ipynb](notebooks/ch19_instrumental_variables.ipynb) | [do](stata/ch19.do) | 3/3 ✅ |
| 20 | [Regression discontinuity](ch20_regression_discontinuity.py) (sharp, fuzzy, density test) | [ipynb](notebooks/ch20_regression_discontinuity.ipynb) | [do](stata/ch20.do) | 37/37 ✅ |
| 21 | [Partial identification](ch21_partial_identification.py) (`sensemakr`, matching, Mantel–Haenszel bounds) | [ipynb](notebooks/ch21_partial_identification.ipynb) | [do](stata/ch21.do) | 30/30 ✅ |

Chapters 1–3, 5–12, 22 and 23 print no Stata estimation code.

**The 1st edition (2021).** This replication also covers the first edition.
Its Stata code, read from the book's site as archived in March 2023
([Wayback Machine](https://web.archive.org/web/20230307/https://theeffectbook.net/)),
has the same examples on the same causaldata files. It has no Chapter 21
(partial identification). It differs from the 2nd edition's code in three places:

- Chapter 4 uses the old `table wc, c(mean earn)` syntax for the same means.
- Chapter 13 reloads the restaurant data from a CSV before the post-lasso
  regression: the same data and the same model.
- Chapter 13 prints `reg inspection_score weekend year, robust` (HC1)
  where the 2nd edition prints `vce(hc3)`. It is compared here as
  `ex13_10_robust1e` (✅).

Its R and Python code differ in packages and style, not in the models:
- R: `margins` becomes `marginaleffects`, and the `fixest` interaction syntax changes.
- Python: the 2nd edition adds `rdrobust` and `rddensity` in Chapter 20, and
  `seaborn.objects` for the graphs.

Not covered:

- **Random resampling:** bootstrap standard errors (Chapters 13–15) are shown
  but not compared; the cross-validated lasso of Chapter 13 has random folds,
  so the regression the book runs after it is compared instead.
- **Mantel–Haenszel bounds for Γ > 1** (`rmhbounds`, Chapter 21): on the
  16,973 matched units Stata overflows and prints missing values for every
  Γ > 1, so only Γ = 1 is compared; `sp.mhbounds` (StatsPAI 1.48.0) reports
  the whole grid. `rbounds` on the same binary outcome is skipped: the book
  itself calls its output garbage.
- The power loop over samples of 10,000–25,000 (Chapter 15) and the graphs.

## Where the book's Stata code needed a change

Both programs use the corrected version, and each do-file says so.

- Chapter 20: `rdrobust ..., covs(nonwhite bpl qob)` stops with "no
  observations" because `bpl` is a string; its numeric `encode` is used.
- Chapter 21: the `AllCovariates` benchmark of `sensemakr` includes `male`,
  the treatment itself. Without it Stata gives R²yz.dx = 0.886 and an adjusted
  estimate of −0.373 (with it: 0.915 and −0.382).
- Chapter 14: `cem ... leg_democrat(#2)` does not split `leg_democrat`
  (`cem` counts cut points), whatever the comment says.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `teffects nnmatch ..., metric(mahalanobis)` | `sp.match(method="nnmatch", metric="mahalanobis", estimand="ATE")` | identical, standard error included |
| `cem x1 x2 x3(#2), tr(d)` | `sp.match(method="cem", n_bins={"x3": 1})` | `cem` counts cut points, `n_bins` counts bins |
| `cem_weights` | `_weight` in `model_info["matched_data"]`, controls × n_c/n_t | StatsPAI stores psmatch2-style weights |
| `teffects ipw` | `sp.ipw(..., se_method="sandwich")` | the default SE of `sp.ipw` is a bootstrap |
| `teffects ipwra` | `sp.g_computation(by_arm=True, ps_covariates=..., se_method="analytic")` | no function named `ipwra`; `sp.from_stata` translates it to this |
| `newey y x, lag(3)` | `sp.regress(..., robust="hac", hac_lags=3, hac_small=True)` | `newey` applies N/(N−K) |
| `ivreghdfe ..., absorb() robust` | `sp.iv(..., absorb=[...], robust="hc1")` | StatsPAI lists the instrumented variables last |
| `psmatch2 d x, outcome(y)` | `sp.psmatch2(..., ps_model="probit")` | psmatch2's default propensity model is probit |
| `rmhbounds y, gamma()` after `psmatch2` | `sp.mhbounds(pm.matched_data, y, "_treated", weights="_weight", support="_support")` | psmatch2's variables are in `matched_data` |
