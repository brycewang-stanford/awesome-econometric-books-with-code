# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.) — in StatsPAI

<img src="cover-vol2.jpg" alt="Cover of Microeconometrics Using Stata, Volume II" width="140" align="right">
<img src="cover.jpg" alt="Cover of Microeconometrics Using Stata, Volume I" width="140" align="right">

A. Colin Cameron and Pravin K. Trivedi, *Microeconometrics Using Stata*,
2nd edition (Stata Press, 2022). The authors' do-files for Chapters 3–28 are
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 927 of 962 results identical, 17 within 1e-2, 17 differ, and 1 Monte Carlo p-value agrees within its error.** Every difference is explained in the report. Full report: [`parity/PARITY.md`](parity/PARITY.md).

**Some StatsPAI results in this book are wrong.** Do not use these without the
workaround:

| Function | Problem | Chapter | Workaround |
|---|---|:-:|---|
| `sp.margins` after `sp.truncreg` | `predict="e(0,.)"` gives NaN without an error when the outcome is large (in dollars) | 19 | none |
| `sp.xtpcse(correlation="ar1")` | does not bound each panel's AR(1) coefficient to [−1, 1]; estimates 1–2% off | 9 | none |
| `sp.xtregar(method="fe")` | standard error of the constant is not `xtregar`'s (0.658 against 0.036) | 9 | none |
| `sp.rreg` | standard errors 3.4% below `rreg`'s on heavy-tailed levels | 3 | none |
| `sp.qte(method="firpo_qte", se="analytic")` | treats the estimated propensity score as known: standard errors 5–7% below `ivqte`'s | 25 | none |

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
`oaxaca`, `hnblogit`, `rdrobust`, `ivqte`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Linear regression](ch03_linear_regression.py) | [ipynb](notebooks/ch03_linear_regression.ipynb) | [do](stata/ch03.do) | 31 ✅ · 1 ⚠️ · 1 ❌ |
| 4 | [Linear regression extensions](ch04_regression_extensions.py) | [ipynb](notebooks/ch04_regression_extensions.ipynb) | [do](stata/ch04.do) | 37/37 ✅ |
| 5 | [Simulation](ch05_simulation.py) | [ipynb](notebooks/ch05_simulation.ipynb) | [do](stata/ch05.do) | 15/15 ✅ |
| 6 | [Correlated errors](ch06_correlated_errors.py) | [ipynb](notebooks/ch06_correlated_errors.ipynb) | [do](stata/ch06.do) | 49 ✅ · 1 ⚠️ |
| 7 | [Instrumental variables](ch07_instrumental_variables.py) | [ipynb](notebooks/ch07_instrumental_variables.ipynb) | [do](stata/ch07.do) | 107 ✅ · 1 ⚠️ |
| 8 | [Linear panel data: basics](ch08_linear_panel.py) | [ipynb](notebooks/ch08_linear_panel.ipynb) | [do](stata/ch08.do) | 64/64 ✅ |
| 9 | [Panel data: extensions](ch09_panel_extensions.py) | [ipynb](notebooks/ch09_panel_extensions.ipynb) | [do](stata/ch09.do) | 33 ✅ · 2 ❌ |
| 10 | [Introduction to nonlinear regression](ch10_nonlinear_intro.py) | [ipynb](notebooks/ch10_nonlinear_intro.ipynb) | [do](stata/ch10.do) | 17/17 ✅ |
| 11 | [Hypothesis tests and power](ch11_hypothesis_tests.py) | [ipynb](notebooks/ch11_hypothesis_tests.ipynb) | [do](stata/ch11.do) | 50/50 ✅ |
| 12 | [Bootstrap](ch12_bootstrap.py) | [ipynb](notebooks/ch12_bootstrap.ipynb) | [do](stata/ch12.do) | 18 ✅ · 1 ⚠️ · 1 ❌ · 1 🎲 |
| 13 | [Nonlinear regression methods](ch13_nonlinear.py) | [ipynb](notebooks/ch13_nonlinear.ipynb) | [do](stata/ch13.do) | 40 ✅ · 2 ❌ |
| 14 | [Flexible regression](ch14_flexible_regression.py) | [ipynb](notebooks/ch14_flexible_regression.ipynb) | [do](stata/ch14.do) | 35 ✅ · 1 ⚠️ · 1 ❌ |
| 15 | [Quantile regression](ch15_quantile.py) | [ipynb](notebooks/ch15_quantile.ipynb) | [do](stata/ch15.do) | 38 ✅ · 1 ❌ |
| 16 | [Nonlinear optimization methods](ch16_ml_methods.py) | [ipynb](notebooks/ch16_ml_methods.ipynb) | [do](stata/ch16.do) | 5/5 ✅ |
| 17 | [Binary outcomes](ch17_binary.py) | [ipynb](notebooks/ch17_binary.ipynb) | [do](stata/ch17.do) | 36/36 ✅ |
| 18 | [Multinomial models](ch18_multinomial.py) | [ipynb](notebooks/ch18_multinomial.ipynb) | [do](stata/ch18.do) | 25 ✅ · 1 ⚠️ |
| 19 | [Tobit and selection](ch19_tobit_selection.py) | [ipynb](notebooks/ch19_tobit_selection.ipynb) | [do](stata/ch19.do) | 57 ✅ · 1 ⚠️ · 1 ❌ |
| 20 | [Count data](ch20_count.py) | [ipynb](notebooks/ch20_count.ipynb) | [do](stata/ch20.do) | 37 ✅ · 2 ❌ |
| 21 | [Duration models](ch21_duration.py) | [ipynb](notebooks/ch21_duration.ipynb) | [do](stata/ch21.do) | 52/52 ✅ |
| 22 | [Nonlinear panel data](ch22_nonlinear_panel.py) | [ipynb](notebooks/ch22_nonlinear_panel.ipynb) | [do](stata/ch22.do) | 20 ✅ · 5 ⚠️ · 1 ❌ |
| 23 | [Heterogeneity and endogeneity](ch23_heterogeneity_endogeneity.py) | [ipynb](notebooks/ch23_heterogeneity_endogeneity.ipynb) | [do](stata/ch23.do) | 16 ✅ · 2 ⚠️ · 2 ❌ |
| 24 | [Treatment evaluation](ch24_treatment_evaluation.py) | [ipynb](notebooks/ch24_treatment_evaluation.ipynb) | [do](stata/ch24.do) | 22 ✅ · 1 ⚠️ |
| 25 | [Endogenous treatment and RD](ch25_treatment_extensions.py) | [ipynb](notebooks/ch25_treatment_extensions.ipynb) | [do](stata/ch25.do) | 30 ✅ · 1 ❌ |
| 26 | [Spatial regression](ch26_spatial.py) | [ipynb](notebooks/ch26_spatial.ipynb) | [do](stata/ch26.do) | 17/17 ✅ |
| 27 | [Semiparametric regression](ch27_semiparametric.py) | [ipynb](notebooks/ch27_semiparametric.ipynb) | [do](stata/ch27.do) | 6 ✅ · 2 ⚠️ · 2 ❌ |
| 28 | [Prediction and model selection](ch28_prediction.py) | [ipynb](notebooks/ch28_prediction.ipynb) | [do](stata/ch28.do) | 70/70 ✅ |

## Not covered

- Chapters 1–2 (Stata basics and data management).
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
| `spregress, gs2sls` | `sp.sar_gmm(w_lags=2)`, `sp.sem_gmm` / `sp.sarar_gmm(method="gs2sls")` | the default `"kp"` is R's Kelejian–Prucha estimator |
| `spregress, ml` | `sp.sar` / `sp.sem(vce="oim")` | Stata reports the observed-information variance |
| `spivregress` | `sp.spatial_iv`, with the lags of the excluded instrument and of the constant added to `instruments=` | `sp.spatial_iv` lags only the exogenous regressors |
| `xtpoisson, fe` | `sp.fepois(vcov="iid", ssc=sp.ssc("xtpoisson"))` | without `ssc` the standard errors are 18% larger |
| `xttobit` with y in dollars | fit y/1,000 and scale back | the same estimates in seconds instead of seven minutes |
| `ml model lf` / `d0` | `sp.mle` with a Python log likelihood | |
| `stcox ..., vce(robust)` / `stcrreg` | `ssc="stata"` / `small_sample=True` | Stata's small-sample factor |
| `teffects ra` / `ipwra` | `sp.g_computation(by_arm=True, se_method="analytic")` | |
| `teffects psmatch` | `sp.match(estimand="ATE")`; standard errors by `nnmatch` on the score | the default estimand is ATT |
| `fmm` | `sp.fmm` | its 10 starts often find a higher likelihood than Stata's default |
| `lpoly ..., kernel(epan2)` | `sp.lpoly(kernel="epanechnikov", bandwidth="rot")` | StatsPAI's default bandwidth is Silverman's |
| `npregress kernel` | `sp.lpoly(bandwidth="cv")` | finds a lower cross-validation criterion than Stata's bandwidth |
| `boottest` interval | `sp.wild_cluster_ci_inv` | `wild_cluster_bootstrap`'s interval is percentile-t |
| `round()` | `np.floor(x + 0.5)` | NumPy rounds halves to even |
