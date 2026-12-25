# Colonescu, *Principles of Econometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Title card for Principles of Econometrics with R" width="180" align="right">

Constantin Colonescu,
[*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/)
(2016, free online), the R companion to Hill, Griffiths and Lim,
*Principles of Econometrics* (4th ed.). The book's code uses `lm`, `plm`,
`AER`, `lmtest`, `sandwich`, `car`, `dynlm`, `tseries`, `vars`, `rugarch`,
`systemfit`, `nnet` and `sampleSelection`. Here every chapter's R code that
produces an estimate, a test or a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.64.0): all 230 results identical.** Compared: coefficients, standard errors, N, F, Wald, χ² and LM
tests, `lincom`/`nlcom`/`margins` results, predictions and their standard
errors, HAC standard errors, exponential smoothing, unit-root, KPSS and
cointegration statistics (Engle–Granger and Phillips–Ouliaris),
VAR impulse responses and variance decompositions, ARCH/GARCH estimates,
panel estimators (FE, RE, Hausman–Taylor) and their tests, SUR, and
discrete-choice, count, Tobit and Heckit models. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

In both GARCH models of Chapter 14, Stata's `arch` stops before the
maximum with its default tolerances; the do-file sets
`ltolerance(1e-12) nrtolerance(1e-12)`, and Stata then arrives at
StatsPAI's estimates.

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai pyreadr jupytext
python rp_data.py                       # downloads the 31 datasets once (under 1 MB) and draws the simulation data
python ch15_panel_data.py               # or open notebooks/ch15_panel_data.ipynb
```

**Where the data come from.** The book loads every dataset from the
author's R package [PoEdata](https://github.com/ccolonescu/PoEdata).
[`rp_data.py`](rp_data.py) downloads the `.rda` files from a fixed commit
of that repository into `~/.cache/rpoe4-data` (or `$RPOE4_CACHE`), and
reads them with `pyreadr`. Run as a script, it also:

- writes each dataset as a `.dta` file for the do-files in
  [`stata/`](stata/);
- draws once, with fixed seeds, the random numbers of the simulations
  (Chapter 2's repeated samples and Monte Carlo, Chapter 4's residuals,
  Chapter 12's random walks) into CSV files.

Python and Stata read the same draws, so their results match exactly; they
differ from the book's, which come from R's generator. The chapter scripts
run without Stata.

## Chapters

| Ch. | Topic | Sections | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [The simple linear regression model](ch02_simple_linear_regression.py) | 2.3–2.9 (prediction, repeated samples, quadratic and log-linear models, indicator variables, Monte Carlo) | [ipynb](notebooks/ch02_simple_linear_regression.ipynb) | [do](stata/ch02.do) | 15/15 ✅ |
| 3 | [Interval estimation and hypothesis testing](ch03_interval_estimation.py) | 3.3–3.7 | [ipynb](notebooks/ch03_interval_estimation.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [Prediction, R-squared and modeling](ch04_prediction_r2_modeling.py) | 4.1–4.7 (forecast intervals, Jarque–Bera, polynomial wheat models, log models) | [ipynb](notebooks/ch04_prediction_r2_modeling.ipynb) | [do](stata/ch04.do) | 15/15 ✅ |
| 5 | [The multiple regression model](ch05_multiple_regression.py) | 5.2–5.7 (`effects`, linear combinations, quadratic and interaction terms) | [ipynb](notebooks/ch05_multiple_regression.ipynb) | [do](stata/ch05.do) | 16/16 ✅ |
| 6 | [Further inference in multiple regression](ch06_further_inference.py) | 6.1–6.7 (F tests, omitted variables, AIC/BIC, RESET, VIF, prediction) | [ipynb](notebooks/ch06_further_inference.ipynb) | [do](stata/ch06.do) | 14/14 ✅ |
| 7 | [Indicator variables](ch07_indicator_variables.py) | 7.1–7.8 (Chow test, log-linear dummies, LPM, Project STAR, difference-in-differences) | [ipynb](notebooks/ch07_indicator_variables.ipynb) | [do](stata/ch07.do) | 26/26 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | 8.2–8.7 (Breusch–Pagan, Goldfeld–Quandt, HC1/HC3, WLS, feasible GLS, LPM) | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 18/18 ✅ |
| 9 | [Time series: stationary variables](ch09_time_series_stationary.py) | 9.2–9.8 (distributed lags, ACF, Breusch–Godfrey, Durbin–Watson, `sandwich` HAC, NLS AR(1), ARDL, AR forecasts, exponential smoothing) | [ipynb](notebooks/ch09_time_series_stationary.ipynb) | [do](stata/ch09.do) | 21/21 ✅ |
| 10 | [Random regressors](ch10_random_regressors.py) | 10.1–10.2 (2SLS, weak instruments, Wu–Hausman, Sargan, Cragg–Donald) | [ipynb](notebooks/ch10_random_regressors.ipynb) | [do](stata/ch10.do) | 9/9 ✅ |
| 11 | [Simultaneous equations models](ch11_simultaneous_equations.py) | truffles and Fulton fish market (reduced forms, 2SLS) | [ipynb](notebooks/ch11_simultaneous_equations.ipynb) | [do](stata/ch11.do) | 8/8 ✅ |
| 12 | [Time series: nonstationarity](ch12_time_series_nonstationary.py) | 12.2–12.5 (spurious regression, ADF, `ndiffs`/KPSS, Engle–Granger, Phillips–Ouliaris, ECM by NLS) | [ipynb](notebooks/ch12_time_series_nonstationary.ipynb) | [do](stata/ch12.do) | 12/12 ✅ |
| 13 | [VEC and VAR models](ch13_var_vec.py) | 13.2–13.4 (VEC, VAR, impulse responses, FEVD) | [ipynb](notebooks/ch13_var_vec.ipynb) | [do](stata/ch13.do) | 11/11 ✅ |
| 14 | [Time-varying volatility and ARCH models](ch14_arch_models.py) | 14.1–14.2 (ARCH LM test, ARCH(1), GARCH(1,1)) | [ipynb](notebooks/ch14_arch_models.ipynb) | [do](stata/ch14.do) | 8/8 ✅ |
| 15 | [Panel data models](ch15_panel_data.py) | 15.1–15.5 (pooled with cluster SEs, LSDV, within, `pFtest`, Honda LM, RE, Hausman, Hausman–Taylor, Grunfeld: `pvcm`, `pooltest`, `gqtest`, SUR) | [ipynb](notebooks/ch15_panel_data.ipynb) | [do](stata/ch15.do) | 23/23 ✅ |
| 16 | [Qualitative and limited dependent variable models](ch16_qualitative_ldv.py) | 16.3–16.10 (probit and its marginal effects, logit/LPM/probit, prediction table, Wald tests, mlogit, conditional logit, ordered probit, Poisson and overdispersion, Tobit, Heckit) | [ipynb](notebooks/ch16_qualitative_ldv.ipynb) | [do](stata/ch16.do) | 29/29 ✅ |

Chapter 1 (installing R and RStudio, `curve` and `plot`) has no estimates.

## How the numbers compare with the book's

Where the R packages and Stata follow different conventions, the scripts
say which one they use. The most common cases:

- **AIC and BIC.** R counts the error variance as a parameter, Stata and
  StatsPAI do not: the book's values are larger by 2 (AIC) and by `log(N)`
  (BIC) (Chapters 6 and 9).
- **Probit standard errors.** `glm` uses the expected information, Stata
  and StatsPAI the observed information, so they differ in the third
  digit (Chapter 16; for the logit the two are the same).
- **Clustered standard errors.** `vcovHC(type="HC0", cluster="group")` has
  no small-sample factor: `sp.regress(vce="cr0")`. Stata's clustered
  standard errors are rescaled to the book's (Chapter 15).
- **SUR.** `systemfit` divides the residual cross-products by
  `T − k` (Stata's `sureg, dfk`). `sp.sureg` and Stata's default `sureg`
  divide by `T`, so their standard errors are the book's divided by
  `sqrt(20/17)`; the coefficients are the same (Chapter 15).
- **`bgtest(fill=NA)`.** `lmtest` drops the first rows of the auxiliary
  regression and then uses the uncentred R² (and, for the F version, the
  uncentred restricted sum of squares) of the shorter sample. Stata's
  `estat bgodfrey, nomiss0` and StatsPAI's `fill="drop"` use the centred
  ones (Chapter 9: F 38.675 against the book's 38.695).
- **GARCH start-up.** `tseries`, `rugarch` and Stata start the variance
  recursion differently; StatsPAI follows Stata (Chapter 14).
- **Simulations** use the shared draws described above, not R's.
- **Term order.** StatsPAI puts an interaction such as `educ:exper` right
  after its main effects, and R puts it last, so `coef(m)[[4]]` is a
  different coefficient in the two; the scripts take coefficients by name
  (Chapter 5).
- **Book errors** are corrected and noted where they occur:
  - Chapter 11's price reduced form regresses `q` instead of `p`.
  - Chapter 16's ordered-probit marginal effects use `pnorm` where the
    derivative needs `dnorm`.

Not covered:

- **MCMC estimators (Chapter 16).** The book fits the conditional logit
  and the ordered probit with `MCMCpack`. Its draws are random, so the
  models are fitted here by maximum likelihood (`sp.clogit`, `sp.oprobit`;
  Stata `clogit`, `oprobit`).
- **No Stata counterpart:** `forecast::ets` (Chapter 9) is reproduced
  with `sp.ets`; Stata has no ETS estimator to compare with.
- **Student-t GARCH models (Chapter 14).** The book fits GARCH(1,1),
  Zakoian's threshold GARCH (`sp.garch(model="tgarch")`) and an
  APARCH-in-mean model (`sp.garch(model="aparch", in_mean=True)`), all
  with Student-t errors. Their degrees of freedom run off to infinity for
  these data, and Stata's `arch, distribution(t)` does not converge. They
  are shown but not compared; the Gaussian GARCH(1,1) is compared instead.
  Stata gives no reference for the threshold and APARCH models even with
  normal errors: its power-ARCH models report a log likelihood that is not
  the sum of the normal log densities at their own predicted variances.
- Graphs and the `head`/`kable` displays.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `lm(y ~ x)` | `sp.regress("y ~ x", data=)` | |
| `predict(m, newdata, interval=)` | `m.predict(newdata=, what="confidence" \| "prediction")`, `sp.predictions` | gives the standard errors as well |
| `car::linearHypothesis` | `sp.test` | the same F or χ² |
| `vcovHAC`, `NeweyWest`, `kernHAC` | `sp.regress(robust="hac", hac_kernel=, hac_bandwidth=, hac_prewhite=, hac_small=)` | `hac_lags="nw1994"` is `NeweyWest(lag=NULL)`; Stata has no such options, so the do-file computes them in Mata |
| `gqtest` | `sp.gqtest(m, order_by=, point=)` | `order_by` takes a regressor or an array (the firm in Chapter 15) |
| `po.test` | `sp.phillips_ouliaris(test="Zalpha")` | Stata: `pperron, noconstant` on the residuals |
| `HoltWinters(beta=FALSE, gamma=FALSE)` | `sp.tssmooth(y, s0=y[0])` | Stata's `tssmooth exponential, s0()` |
| `ivreg(y ~ x + w \| z + w)` | `sp.iv("y ~ w + (x ~ z)", small=True)` | `small=True` for R's t and F; `rpfit.exog_first` puts the terms in Stata's order (StatsPAI 1.48.0 lists the endogenous regressors first) |
| `plm(model="within" / "random")` | `sp.panel(method="fe" / "re")` | Swamy–Arora is the default |
| `plmtest(pooled)` (Honda) | `sqrt(PanelResults.bp_lm_test()["statistic"])` | |
| `phtest(fe, re)` | `sp.hausman(fe, re)` | |
| `plm(model="ht")` | `sp.xthtaylor(endog=[...])` | |
| `pooltest` | `sp.chow_test` | |
| `multinom(y ~ x)` | `sp.mlogit(..., base=0)` | `base=` is the position of the base outcome among the sorted outcomes, not its value |
| `predict(multinom, newdata, "probs")` | `sp.margins_at(m, at=, predict="pr", category=k)` | one call per outcome |
| `AER::dispersiontest` | `sp.dispersiontest` | |
| `AER::tobit` | `sp.tobit(data, y=, x=, ll=0)` | |
| `sampleSelection::selection(method="ml")` | `sp.heckman(..., method="ml")` | |
