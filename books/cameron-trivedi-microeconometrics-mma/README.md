# Cameron and Trivedi, *Microeconometrics: Methods and Applications* — in StatsPAI

<img src="cover.jpg" alt="Cover of Microeconometrics: Methods and Applications" width="180" align="right">

A. Colin Cameron and Pravin K. Trivedi, *Microeconometrics: Methods and
Applications* (Cambridge University Press, 2005). The authors' Stata
programs for Chapters 4–27 are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata: 497 of 508 results identical, 9 within 1e-2, 2 differ.** Every difference is explained in the
report. Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-cameron-trivedi-microeconometrics-mma-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-cameron-trivedi-microeconometrics-mma-done.md).

**Some StatsPAI results in this book are wrong.** Do not use these without
the workaround:

| Function | Problem | Chapter | Workaround |
|---|---|:-:|---|
| `sp.probit` | completely separated data: reports `converged=True` with huge finite coefficients (Stata stops, `r(2000)`) | 7 | check for separation before trusting a fit |
| `sp.lpoly(kernel="uniform")` | the window includes \|z\| = 1; Stata's `rectangle` kernel does not | 9 | none (differs when data sit on the window edge) |
| `sp.fepois(vcov="iid")` | the variance is scaled by (n−1)/(n−K) with the fixed effects in K: standard errors 11.8% above `xtpoisson, fe` in Chapter 23 | 23, 24 | Poisson with group dummies (`sp.poisson("y ~ x + C(id)")`) |
| `CoxResult.baseline_hazard()` | the baseline survival is exp(−H₀), not Stata's Kalbfleisch–Prentice `basesurv()` | 19 | compute Kalbfleisch–Prentice by hand (as `ch19_competing_risks.py` does) |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python mma_data.py                     # downloads the authors' programs and data once
python mma_sim.py                      # draws the shared bootstrap resamples and Monte Carlo data once
python ch20_count_data.py              # or open notebooks/ch20_count_data.ipynb
```

[`mma_data.py`](mma_data.py) downloads the book's zip file
([`mma10252005.zip`](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html))
into `~/.cache/mma-data` (or `$MMA_CACHE`) and unpacks it there; the
Chapter 26–27 programs and data sets, posted after the zip, are fetched one
by one from the same page. `read("name.asc", names=[...])` reads the
free-format ASCII files as Stata's `infile` does.

Stata's and NumPy's random-number generators differ, so
[`mma_sim.py`](mma_sim.py) draws every random number the chapters use, once
and with fixed seeds, into the same cache: bootstrap resamples (frequency
weights, by observation or by cluster) and Monte Carlo data. Both programs
read the same files. The ten multiple imputations of Chapter 27 are drawn
by `sp.mice` in `ch27_missing_data.py` and written to the cache: run that
script before `stata/ch27.do`.

The do-files in [`stata/`](stata/) read the same cache and write
`parity/stata_results/chNN.csv`; `python tools/compare.py
books/cameron-trivedi-microeconometrics-mma` compares them with the
scripts. Community Stata command used: `psmatch2` (Chapter 25).

Shared helpers: [`mmafit.py`](mmafit.py) (results in the shape of the Stata
export), [`mma_duration.py`](mma_duration.py) (Kaplan–Meier columns as
`sts gen`, Weibull and inverse-Gaussian frailty by maximum likelihood),
[`mma_panel.py`](mma_panel.py) (panel and cluster bootstrap resamples,
gamma random-effects Poisson).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [Linear Models](ch04_linear_models.py) | [ipynb](notebooks/ch04_linear_models.ipynb) | [do](stata/ch04.do) | 33/33 ✅ |
| 5 | [Maximum Likelihood and Nonlinear Least-Squares Estimation](ch05_ml_and_nls.py) | [ipynb](notebooks/ch05_ml_and_nls.ipynb) | [do](stata/ch05.do) | 26/26 ✅ |
| 6 | [GMM and Systems Estimation: nonlinear 2SLS](ch06_gmm_and_systems.py) | [ipynb](notebooks/ch06_gmm_and_systems.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [Hypothesis Tests](ch07_hypothesis_tests.py) | [ipynb](notebooks/ch07_hypothesis_tests.ipynb) | [do](stata/ch07.do) | 31/31 ✅ |
| 8 | [Specification Tests and Model Selection](ch08_specification_tests.py) | [ipynb](notebooks/ch08_specification_tests.ipynb) | [do](stata/ch08.do) | 22 ✅ · 1 ⚠️ |
| 9 | [Semiparametric Methods: kernel density and nonparametric regression](ch09_semiparametric.py) | [ipynb](notebooks/ch09_semiparametric.ipynb) | [do](stata/ch09.do) | 13 ✅ · 2 ❌ |
| 10 | [Numerical Optimization: Newton–Raphson by hand](ch10_numerical_optimization.py) | [ipynb](notebooks/ch10_numerical_optimization.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Bootstrap Methods](ch11_bootstrap.py) | [ipynb](notebooks/ch11_bootstrap.ipynb) | [do](stata/ch11.do) | 5/5 ✅ |
| 12 | [Simulation-Based Methods](ch12_simulation_methods.py) | [ipynb](notebooks/ch12_simulation_methods.ipynb) | [do](stata/ch12.do) | 13/13 ✅ |
| 13 | [Bayesian Methods: Bayes' theorem for a normal mean](ch13_bayesian.py) | [ipynb](notebooks/ch13_bayesian.ipynb) | [do](stata/ch13.do) | 4/4 ✅ |
| 14 | [Binary Outcome Models](ch14_binary_outcomes.py) | [ipynb](notebooks/ch14_binary_outcomes.ipynb) | [do](stata/ch14.do) | 15/15 ✅ |
| 15 | [Multinomial Models](ch15_multinomial_models.py) | [ipynb](notebooks/ch15_multinomial_models.ipynb) | [do](stata/ch15.do) | 20/20 ✅ |
| 16 | [Tobit and Selection Models](ch16_tobit_and_selection.py) | [ipynb](notebooks/ch16_tobit_and_selection.ipynb) | [do](stata/ch16.do) | 24/24 ✅ |
| 17 | [Models of Duration Data](ch17_duration_models.py) | [ipynb](notebooks/ch17_duration_models.ipynb) | [do](stata/ch17.do) | 33/33 ✅ |
| 18 | [Mixture Models and Unobserved Heterogeneity](ch18_duration_heterogeneity.py) | [ipynb](notebooks/ch18_duration_heterogeneity.ipynb) | [do](stata/ch18.do) | 19/19 ✅ |
| 19 | [Models of Multiple Hazards: competing risks](ch19_competing_risks.py) | [ipynb](notebooks/ch19_competing_risks.ipynb) | [do](stata/ch19.do) | 36/36 ✅ |
| 20 | [Models of Count Data](ch20_count_data.py) | [ipynb](notebooks/ch20_count_data.ipynb) | [do](stata/ch20.do) | 10/10 ✅ |
| 21 | [Linear Panel Models: Basics](ch21_linear_panel.py) | [ipynb](notebooks/ch21_linear_panel.ipynb) | [do](stata/ch21.do) | 52 ✅ · 3 ⚠️ |
| 22 | [Linear Panel Models: Extensions (panel GMM)](ch22_panel_gmm.py) | [ipynb](notebooks/ch22_panel_gmm.ipynb) | [do](stata/ch22.do) | 24/24 ✅ |
| 23 | [Nonlinear Panel Models](ch23_nonlinear_panel.py) | [ipynb](notebooks/ch23_nonlinear_panel.ipynb) | [do](stata/ch23.do) | 16 ✅ · 4 ⚠️ |
| 24 | [Stratified and Clustered Samples](ch24_clustered_data.py) | [ipynb](notebooks/ch24_clustered_data.ipynb) | [do](stata/ch24.do) | 21/21 ✅ |
| 25 | [Treatment Evaluation](ch25_treatment_evaluation.py) | [ipynb](notebooks/ch25_treatment_evaluation.ipynb) | [do](stata/ch25.do) | 38 ✅ · 1 ⚠️ |
| 26 | [Measurement Error Models](ch26_measurement_error.py) | [ipynb](notebooks/ch26_measurement_error.ipynb) | [do](stata/ch26.do) | 7/7 ✅ |
| 27 | [Missing Data and Imputation](ch27_missing_data.py) | [ipynb](notebooks/ch27_missing_data.ipynb) | [do](stata/ch27.do) | 24/24 ✅ |

## Not covered

- Chapters 1–3 have no programs.
- LIMDEP and SAS programs: nonlinear 2SLS data generation
  (`mma06p1nl2sls.lim`; the estimates are reproduced from its data),
  maximum score (`mma14p2maxscore.lim`), the LIMDEP multinomial and nested
  logit programs (`mma15p3mnl.lim`, `mma15p4gev.lim`), and Gibbs sampling
  (`mma13p2bayesgibbs.sas`). The SAS multiple imputations of Chapter 27 are
  replaced by `sp.mice` imputations pooled by both programs.
- The CLAD estimates of Chapter 16 (user-written `clad`, bootstrap
  standard errors).
- Lowess and k-nearest-neighbour smoothers of Chapter 9 (no StatsPAI
  counterpart): the regression curves are compared as `lpoly` fits.
- Becker and Ichino's `attnd`/`attr`/`atts`/`attk` (Chapter 25) break ties
  at random and bootstrap their standard errors; they are replaced by
  deterministic nearest-neighbour (`teffects psmatch`), kernel and radius
  (`psmatch2`) matching.
- Chapter 27's first column (no data missing): the authors publish only the
  data sets with missing values.
- Graphs are not compared, only the numbers behind them.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `estat hettest` | `sp.estat(res, "hettest", variables="fitted", version="normal")` | StatsPAI's default is Koenker's NR² on all regressors |
| `vce(robust)` after likelihood estimators | `robust="robust"` | Stata scales by N/(N−1); `"hc1"` scales by N/(N−K) |
| `streg, dist(weibull)` / `dist(exponential)` (PH metric) | `sp.survreg(dist=...)`, then −β/σ by the delta method | `sp.survreg` is AFT only |
| `streg, dist(gompertz)`, `frailty(invgauss)` | maximum likelihood by hand (`mma_duration.ph_ml`) | not in `sp.survreg` |
| `streg, frailty(gamma)` log likelihood | `model_info["ll_log_time"]` | the log likelihood Stata reports |
| `stcox, vce(robust)` | `sp.cox(..., robust="robust", ssc="stata")` | Stata's N/(N−1) |
| `stcox, basesurv()` | Kalbfleisch–Prentice by hand | `baseline_hazard()` gives exp(−H₀) |
| `sts gen na` | cumulative sum of d/n from `kaplan_meier().survival_table` | no Nelson–Aalen estimator |
| `xtpoisson, re` | `mma_panel.xtpoisson_re` | no gamma random-effects Poisson |
| `xtpoisson, fe` | `sp.poisson("y ~ x + C(id)")` without the all-zero panels | `sp.fepois(vcov="iid")` has the same coefficients, but its variance carries fixest's (n−1)/(n−K) with the fixed effects in K |
| `xtgee, vce(robust)` | `sp.gee(vce="robust")` × sqrt(G/(G−1)) | Stata's G/(G−1) factor is not applied |
| `xtpoisson, re normal` | `mepoisson ... , intpoints(12)` = `sp.mepoisson(nAGQ=12)` | Stata's `xtpoisson, re normal` fails on the patent data |
| `xtgee` | `sp.gee(..., vce="model", dof_correction=False)` | |
| `xtreg, be / fe / re / mle` | `sp.panel(method="be" / "fe" / "re" / "mle", ssc="stata")` | |
| `teffects psmatch, atet` | `sp.match(method="nearest", distance="propensity", estimand="ATT", ties="all", se_method="abadie_imbens_2016")` | |
| `psmatch2, kernel` / `radius` | `sp.psmatch2(method="kernel", kernel="normal", bwidth=0.06)` / `method="radius"` | |
| `mi estimate` | `sp.mi_estimate(sp.mice(...), estimator)` | the same imputed data sets give identical pooled results |
| `bootstrap, cluster(id) idcluster()` | `mma_panel.boot_panel` with the shared weights | a panel drawn twice becomes two panels |
| `ivregress 2sls` | `sp.ivreg("y ~ (x ~ z) + w")` | StatsPAI 1.47 lists the endogenous terms last |
