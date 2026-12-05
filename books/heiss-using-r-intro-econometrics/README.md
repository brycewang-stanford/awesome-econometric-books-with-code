# Heiss, *Using R for Introductory Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Using R for Introductory Econometrics" width="180" align="right">

Florian Heiss,
[*Using R for Introductory Econometrics*](http://www.urfie.net/)
(2nd edition, 2020, free online). It is the R companion to Wooldridge's
*Introductory Econometrics*. The book's code uses `lm()` together with the
car, lmtest, sandwich, plm, AER, systemfit, mfx, censReg, survival,
sampleSelection, dynlm and quantreg packages. Here every script that
produces a number is redone in Python with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The Python edition of the same book
is in [`../heiss-using-python-intro-econometrics`](../heiss-using-python-intro-econometrics/).

**Parity with Stata: all 270 results identical (✅ ≤ 1e-4 relative).**
The comparisons cover:

- coefficients, standard errors (classical, HC0, HC3, Newey–West, clustered) and N;
- t, F, LM, Wald, LR and Hausman tests, and RESET, Breusch–Pagan, White,
  Durbin–Watson, Breusch–Godfrey and encompassing tests;
- confidence and prediction intervals, forecasts and their errors;
- ANOVA F statistics, VIFs, studentized residuals and LAD;
- fixed, random and correlated random effects, and first differences (with
  plm's constant);
- 2SLS and 3SLS, logit, probit, likelihood ratio tests and average partial
  effects;
- Poisson and quasi-Poisson, Tobit and its partial effects, censored
  (`survreg`) and Heckman regressions;
- the ADF test;
- every Monte Carlo study of the book.

The full report is in [`parity/PARITY.md`](parity/PARITY.md). Notes on
StatsPAI, in Chinese, are in
[`StatsPAI问题汇总-heiss-using-r-intro-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-heiss-using-r-intro-econometrics-done.md).
The book's own R scripts are in [`original/`](original/).

## Run it

```bash
pip install statspai wooldridge jupytext
python ch14_panel_methods.py   # or open notebooks/ch14_panel_methods.ipynb
python hr_data.py              # only for the Stata run: exports the data as .dta
```

**Where the data come from.** The book loads Wooldridge's data sets from
R's `wooldridge` package (`data(wage1, package="wooldridge")`). The scripts
read the same data sets from the Python
[`wooldridge`](https://pypi.org/project/wooldridge/) package, through
[`hr_data.py`](hr_data.py). Chapter 7 also uses `CPS1985` from R's AER
package, which `hr_data.py` downloads once from a fixed commit of
[Rdatasets](https://github.com/vincentarelbundock/Rdatasets).

`python hr_data.py` writes every data set the chapters use as a `.dta`
file into `~/.cache/heiss-r-data` (or `$HEISSR_CACHE`). The do-files in
[`stata/`](stata/) read those files, so both programs see the same numbers.

**Simulations.** R, NumPy and Stata all draw different random numbers. The
chapter scripts make their draws with NumPy, using the book's seeds,
sample sizes and numbers of replications, and save them to `<cache>/sim/`.
The do-files read those draws with a small Mata reader, `hp_draws` in
[`stata/hr_setup.do`](stata/hr_setup.do), so the Monte Carlo results of
StatsPAI and Stata are exactly the same. They are not the numbers printed
in the book, which come from R's generator; they agree with them only up to
simulation noise. Run a chapter script before its do-file. Where the book
calls `lm()` 10,000 times, the scripts compute the same simple regression
in closed form, vectorized over the replications. That is `ols_slr` in
[`hrfit.py`](hrfit.py), checked against `sp.regress` on the first
replication.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction: distributions, descriptive statistics, simulation](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 16/16 ✅ |
| 2 | [The simple regression model](ch02_simple_regression.py) | [ipynb](notebooks/ch02_simple_regression.ipynb) | [do](stata/ch02.do) | 21/21 ✅ |
| 3 | [Multiple regression analysis: estimation](ch03_multiple_regression.py) | [ipynb](notebooks/ch03_multiple_regression.ipynb) | [do](stata/ch03.do) | 14/14 ✅ |
| 4 | [Multiple regression analysis: inference](ch04_inference.py) | [ipynb](notebooks/ch04_inference.ipynb) | [do](stata/ch04.do) | 19/19 ✅ |
| 5 | [OLS asymptotics](ch05_asymptotics.py) | [ipynb](notebooks/ch05_asymptotics.ipynb) | [do](stata/ch05.do) | 8/8 ✅ |
| 6 | [Further issues](ch06_further_issues.py) | [ipynb](notebooks/ch06_further_issues.ipynb) | [do](stata/ch06.do) | 21/21 ✅ |
| 7 | [Qualitative regressors](ch07_qualitative.py) | [ipynb](notebooks/ch07_qualitative.ipynb) | [do](stata/ch07.do) | 15/15 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 29/29 ✅ |
| 9 | [Specification and data issues](ch09_specification.py) | [ipynb](notebooks/ch09_specification.ipynb) | [do](stata/ch09.do) | 15/15 ✅ |
| 10 | [Basic regression analysis with time series](ch10_time_series.py) | [ipynb](notebooks/ch10_time_series.ipynb) | [do](stata/ch10.do) | 11/11 ✅ |
| 11 | [Further issues with time series](ch11_time_series_further.py) | [ipynb](notebooks/ch11_time_series_further.ipynb) | [do](stata/ch11.do) | 5/5 ✅ |
| 12 | [Serial correlation and heteroskedasticity in time series](ch12_serial_correlation.py) | [ipynb](notebooks/ch12_serial_correlation.ipynb) | [do](stata/ch12.do) | 14/14 ✅ |
| 13 | [Pooled cross-sections and simple panel data methods](ch13_pooled_panel.py) | [ipynb](notebooks/ch13_pooled_panel.ipynb) | [do](stata/ch13.do) | 9/9 ✅ |
| 14 | [Advanced panel data methods](ch14_panel_methods.py) | [ipynb](notebooks/ch14_panel_methods.ipynb) | [do](stata/ch14.do) | 18/18 ✅ |
| 15 | [Instrumental variables and 2SLS](ch15_instrumental_variables.py) | [ipynb](notebooks/ch15_instrumental_variables.ipynb) | [do](stata/ch15.do) | 13/13 ✅ |
| 16 | [Simultaneous equations models](ch16_simultaneous_equations.py) | [ipynb](notebooks/ch16_simultaneous_equations.ipynb) | [do](stata/ch16.do) | 4/4 ✅ |
| 17 | [Limited dependent variables and sample selection](ch17_limited_dependent.py) | [ipynb](notebooks/ch17_limited_dependent.ipynb) | [do](stata/ch17.do) | 25/25 ✅ |
| 18 | [Advanced time series topics](ch18_advanced_time_series.py) | [ipynb](notebooks/ch18_advanced_time_series.ipynb) | [do](stata/ch18.do) | 13/13 ✅ |

Not covered:

- **Chapter 1's R tutorial.** These scripts teach the language itself:
  objects, vectors, matrices, lists, data frames, `RData` files, random
  numbers, the `ggplot2` graphs of the `mpg` data and the World Bank data
  downloaded with `WDI`. Its statistics scripts are covered: distributions,
  descriptive statistics, confidence intervals, tests and simulations.
- **Chapter 19.** It is about organizing a project and writing reports with
  knitr and R Markdown (`LaTeXwithR.R`, `projecty-master.R`,
  `ultimate-calcs.R`).
- **The scripts that download share prices from Yahoo Finance.** These are
  `Example-quantmod.R`, `Example-EffMkts.R` and `Example-ARCH.R`. Yahoo
  revises its adjusted prices, so there is no fixed number to compare with.
  Example 11.4 and the ARCH regression of Example 12.9 are covered with the
  book's NYSE data.
- **`sandwich::vcovHAC` in Example 12.7.** It uses a quadratic spectral
  kernel with Andrews' automatic bandwidth, which neither StatsPAI nor Stata
  offers. The script compares Newey–West standard errors instead and quotes
  the book's `vcovHAC` standard errors in the text.
- **Figures that only draw a formula.** The figures of data and of
  simulations are kept.

## Where the StatsPAI code needed care

| Book (R) | StatsPAI | Stata | Why |
|---|---|---|---|
| `car::hccm(reg)` | `sp.regress(..., robust="hc3")` | `regress ..., vce(hc3)` | `hccm` is HC3 by default, not Stata's HC1 |
| `hccm(reg, type="hc0")` | `robust="hc0"` | `regress`, then `e(V)` × (n−k)/n ([`hc0.ado`](stata/hc0.ado)) | Stata has no HC0 option |
| `car::Anova(reg)` | `sp.test` of each factor's coefficients | `testparm` | StatsPAI has no ANOVA table; without interactions the type II F is the joint test |
| `lmtest::resettest(reg)` | `sp.estat(fit, "reset", powers=3)` | ŷ² and ŷ³ by hand | `estat ovtest` always uses powers 2–4 |
| `lmtest::bgtest(reg, order=3, type="F")` | `sp.estat(fit, "bgodfrey", lags=3, version="fstat")` | auxiliary regression with the first lags set to 0 | the book's manual test drops those rows instead; both are kept |
| `orcutt::cochrane.orcutt` | `sp.prais(..., method="corc")` | `prais ..., corc` | — |
| `sandwich::vcovHAC` | not available; `robust="hac", hac_lags=2, hac_small=True` | `newey ..., lag(2)` | see "Not covered" |
| `plm(..., model="fd")` | `sp.panel(..., method="fd", constant=True)` | `regress D.(...)` | plm keeps a constant in the differenced equation |
| `coeftest(reg, vcovHC)` after `plm` | `cluster="county"`, standard errors × √((G−1)/G · (N−K)/(N−1)) | `vce(cluster county)`, `e(V)` rescaled ([`vscale.ado`](stata/vscale.ado)) | plm's clustered variance has no small-sample factor, and StatsPAI offers none without one; `vcovHC(type="sss")` is Stata's and is compared directly |
| `plm(..., model="within" / "random")` | `sp.panel(method="fe" / "re")` | `xtreg, fe` / `xtreg, re` | StatsPAI orders terms its own way; the do-files list them in the same order |
| `AER::ivreg` | `sp.ivreg("y ~ x + (d ~ z)")` | `ivregress 2sls ..., small` | StatsPAI lists the instrumented regressor last, Stata first: `endog_first` in [`hrfit.py`](hrfit.py) reorders |
| `systemfit(..., method="3SLS")` | `sp.three_sls` | `reg3` | systemfit divides the residual covariance by √((N−K₁)(N−K₂)); `reg3, dfk` gives the book's numbers, StatsPAI has no such option |
| `mfx::logitmfx(..., atmean=FALSE)` | `sp.margins(fit)` with `expersq` as a column | `margins, dydx(*)` with `expersq` a variable | mfx differentiates `I(exper^2)` as a variable of its own |
| `lrtest(restr, unrestr)` (restricted model a logit) | log likelihoods of `sp.logit` and `sp.probit` | `2*(ll_probit − ll_logit)` | the book compares a probit with a restricted logit; kept as in the book |
| `censReg`, `margEff(...)` | `sp.tobit(..., ll=0)`, `sp.margins(..., predict="ystar(0,.)", method="mem")` | `tobit, ll(0)`, `margins, dydx(*) predict(ystar(0,.)) atmeans` | σ is compared on its own (Stata stores var(e)) |
| `survreg(Surv(log(durat), uncensored, type="right") ...)` | `sp.intreg` with upper bound `NaN` when censored | `intreg` | σ is compared on its own (Stata stores ln σ) |
| `sampleSelection::selection(..., method="2step")` | `sp.heckman(..., method="twostep")` | `heckman ..., twostep` | — |
| `ur.df(..., type="trend", lags=1)` | `sp.regress` of the ADF regression, `sp.unitroot` | `dfuller lgdp, trend lags(1)` | `sp.unitroot` has no regression table |
| `glm(..., family=quasipoisson)` | `sp.glm(..., family="poisson", scale="x2")` | `glm ..., family(poisson) scale(x2)` | — |
