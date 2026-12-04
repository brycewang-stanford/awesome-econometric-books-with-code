# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.) — in StatsPAI

<img src="cover-vol2.jpg" alt="Cover of Microeconometrics Using Stata, Volume II" width="140" align="right">
<img src="cover.jpg" alt="Cover of Microeconometrics Using Stata, Volume I" width="140" align="right">

A. Colin Cameron and Pravin K. Trivedi, *Microeconometrics Using Stata*,
2nd edition (Stata Press, 2022). The authors' do-files for Chapters 3–28 are
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time.

**Parity with Stata: 864 of 908 results identical, 13 within 1e-2, 30 differ, and 1 Monte Carlo p-value agrees within its error.** Every difference is explained in the report. Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-microeconometrics-using-stata-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-microeconometrics-using-stata-done.md).

**Some StatsPAI results in this book are wrong.** Do not use these without the
workaround:

| Function | Problem | Chapter | Workaround |
|---|---|:-:|---|
| `sp.panel_fgls` | `panels="correlated"` is ignored; AR(1) results differ from `xtgls` | 9 | none |
| `sp.ivprobit` | maximum-likelihood standard errors wrong when regressors differ greatly in scale | 17 | rescale the regressors |
| `sp.truncreg` | does not converge with a large outcome, and returns the coefficients anyway | 19 | divide y by 1,000 |
| `sp.xttobit` | diverges with a large outcome | 22 | divide y by 1,000 |
| `sp.panel_logit(method="re")` | default quadrature is up to 4% off when σ_u is large | 22 | `n_quadrature=30` |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python mus_data.py                        # downloads the authors' data once and draws the simulated data
python ch07_instrumental_variables.py     # or open notebooks/ch07_instrumental_variables.ipynb
```

[`mus_data.py`](mus_data.py) downloads the book's data from
[stata-press.com](https://www.stata-press.com/data/mus2/mus2.zip) into
`~/.cache/mus2-data` (or `$MUS2_CACHE`). It also draws, once and with fixed
seeds, every random number the chapters use (simulated data, subsamples,
folds, Monte Carlo replications): Stata's and NumPy's generators differ, so
both programs read the same files. The do-files in [`stata/`](stata/) read the
same cache.

Community Stata commands used: `ivreg2`, `ranktest`, `weakivtest`, `weakiv`,
`jive`, `xtscc`, `xtabond2`, `xtoverid`, `boottest`, `qreg2`, `vcemway`,
`oaxaca`, `hnblogit`, `rdrobust`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Linear regression](ch03_linear_regression.py) | [ipynb](notebooks/ch03_linear_regression.ipynb) | [do](stata/ch03.do) | 31/31 ✅ |
| 4 | [Linear regression extensions](ch04_regression_extensions.py) | [ipynb](notebooks/ch04_regression_extensions.ipynb) | [do](stata/ch04.do) | 36/36 ✅ |
| 5 | [Simulation](ch05_simulation.py) | [ipynb](notebooks/ch05_simulation.ipynb) | [do](stata/ch05.do) | 15/15 ✅ |
| 6 | [Correlated errors](ch06_correlated_errors.py) | [ipynb](notebooks/ch06_correlated_errors.ipynb) | [do](stata/ch06.do) | 38 ✅ · 2 ⚠️ |
| 7 | [Instrumental variables](ch07_instrumental_variables.py) | [ipynb](notebooks/ch07_instrumental_variables.ipynb) | [do](stata/ch07.do) | 107 ✅ · 1 ⚠️ |
| 8 | [Linear panel data: basics](ch08_linear_panel.py) | [ipynb](notebooks/ch08_linear_panel.ipynb) | [do](stata/ch08.do) | 63 ✅ · 1 ❌ |
| 9 | [Panel data: extensions](ch09_panel_extensions.py) | [ipynb](notebooks/ch09_panel_extensions.ipynb) | [do](stata/ch09.do) | 24 ✅ · 6 ❌ |
| 10 | [Introduction to nonlinear regression](ch10_nonlinear_intro.py) | [ipynb](notebooks/ch10_nonlinear_intro.ipynb) | [do](stata/ch10.do) | 16/16 ✅ |
| 11 | [Hypothesis tests and power](ch11_hypothesis_tests.py) | [ipynb](notebooks/ch11_hypothesis_tests.ipynb) | [do](stata/ch11.do) | 50/50 ✅ |
| 12 | [Bootstrap](ch12_bootstrap.py) | [ipynb](notebooks/ch12_bootstrap.ipynb) | [do](stata/ch12.do) | 18 ✅ · 1 ⚠️ · 1 ❌ · 1 🎲 |
| 13 | [Nonlinear regression methods](ch13_nonlinear.py) | [ipynb](notebooks/ch13_nonlinear.ipynb) | [do](stata/ch13.do) | 36 ✅ · 2 ❌ |
| 14 | [Flexible regression](ch14_flexible_regression.py) | [ipynb](notebooks/ch14_flexible_regression.ipynb) | [do](stata/ch14.do) | 34 ✅ · 1 ⚠️ · 1 ❌ |
| 15 | [Quantile regression](ch15_quantile.py) | [ipynb](notebooks/ch15_quantile.ipynb) | [do](stata/ch15.do) | 37 ✅ · 1 ❌ |
| 17 | [Binary outcomes](ch17_binary.py) | [ipynb](notebooks/ch17_binary.ipynb) | [do](stata/ch17.do) | 31 ✅ · 1 ❌ |
| 18 | [Multinomial models](ch18_multinomial.py) | [ipynb](notebooks/ch18_multinomial.ipynb) | [do](stata/ch18.do) | 23 ✅ · 1 ❌ |
| 19 | [Tobit and selection](ch19_tobit_selection.py) | [ipynb](notebooks/ch19_tobit_selection.ipynb) | [do](stata/ch19.do) | 57 ✅ · 1 ❌ |
| 20 | [Count data](ch20_count.py) | [ipynb](notebooks/ch20_count.ipynb) | [do](stata/ch20.do) | 29 ✅ · 2 ⚠️ · 2 ❌ |
| 21 | [Duration models](ch21_duration.py) | [ipynb](notebooks/ch21_duration.ipynb) | [do](stata/ch21.do) | 47 ✅ · 3 ❌ |
| 22 | [Nonlinear panel data](ch22_nonlinear_panel.py) | [ipynb](notebooks/ch22_nonlinear_panel.ipynb) | [do](stata/ch22.do) | 18 ✅ · 3 ⚠️ · 3 ❌ |
| 23 | [Heterogeneity and endogeneity](ch23_heterogeneity_endogeneity.py) | [ipynb](notebooks/ch23_heterogeneity_endogeneity.ipynb) | [do](stata/ch23.do) | 16 ✅ · 2 ⚠️ · 2 ❌ |
| 24 | [Treatment evaluation](ch24_treatment_evaluation.py) | [ipynb](notebooks/ch24_treatment_evaluation.ipynb) | [do](stata/ch24.do) | 20 ✅ · 1 ⚠️ |
| 25 | [Endogenous treatment and RD](ch25_treatment_extensions.py) | [ipynb](notebooks/ch25_treatment_extensions.ipynb) | [do](stata/ch25.do) | 30/30 ✅ |
| 26 | [Spatial regression](ch26_spatial.py) | [ipynb](notebooks/ch26_spatial.ipynb) | [do](stata/ch26.do) | 11 ✅ · 5 ❌ |
| 27 | [Semiparametric regression](ch27_semiparametric.py) | [ipynb](notebooks/ch27_semiparametric.ipynb) | [do](stata/ch27.do) | 7/7 ✅ |
| 28 | [Prediction and model selection](ch28_prediction.py) | [ipynb](notebooks/ch28_prediction.ipynb) | [do](stata/ch28.do) | 70/70 ✅ |

## Not covered

- Chapters 1–2 (Stata basics and data management).
- Chapter 16 (writing your own likelihood with `ml` / Mata): StatsPAI has no
  user-likelihood command.
- Chapters 29–30 (Bayesian methods): results are MCMC draws.
- Bootstrap standard errors, graphs, and commands without a StatsPAI
  counterpart; each chapter script says which, at the top.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `vce(robust)` after likelihood estimators | `robust="robust"` | Stata scales by N/(N−1); `"hc1"` scales by N/(N−K) |
| `ivregress 2sls` | `sp.iv(..., small=False)` | large-sample statistics are Stata's default |
| `ivregress gmm, igmm` | `sp.gmm(method="iterative")` on the IV moments | no `igmm` in `sp.iv` |
| `xtabond ..., pre(w, lag(1,2))` | `predetermined=["L(0/1).w"], predetermined_lags=(2, 3)` | Stata's `L(1/2).L.w` instruments are lags 2–3 of w |
| `xtdpdsys` | `sp.xtdpdsys(...)` | matches with no extra options |
| `spregress, gs2sls` | `sp.iv` with W·1 among the instruments | `sp.sar_gmm` leaves that instrument out |
| `stcox ..., vce(robust)` / `stcrreg` | `ssc="stata"` / `small_sample=True` | Stata's small-sample factor |
| `teffects ra` / `ipwra` | `sp.g_computation(by_arm=True, se_method="analytic")` | |
| `teffects psmatch` | `sp.match(estimand="ATE")`; standard errors by `nnmatch` on the score | the default estimand is ATT |
| `fmm` | `sp.fmm` | its 10 starts often find a higher likelihood than Stata's default |
| `lpoly ..., kernel(epan2)` | `sp.lpoly(kernel="epanechnikov", bandwidth=h)` | StatsPAI's default bandwidth is Silverman's |
| `boottest` interval | `sp.wild_cluster_ci_inv` | `wild_cluster_bootstrap`'s interval is percentile-t |
| `round()` | `np.floor(x + 0.5)` | NumPy rounds halves to even |
