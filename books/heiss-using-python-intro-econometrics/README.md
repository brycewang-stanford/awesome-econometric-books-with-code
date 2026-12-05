# Heiss and Brunner, *Using Python for Introductory Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Using Python for Introductory Econometrics" width="180" align="right">

Florian Heiss and Daniel Brunner,
[*Using Python for Introductory Econometrics*](http://www.upfie.net/)
(2nd edition, 2024, free online). It is the Python companion to Wooldridge's
*Introductory Econometrics*. The book's code uses statsmodels, linearmodels,
SciPy and NumPy. Here every script that produces a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: all 285 results identical (✅ ≤ 1e-4 relative).**
The comparisons cover:

- coefficients, standard errors (classical, HC0, HC3, HAC, clustered) and N;
- t, F, LM, Wald, LR and Hausman tests, and RESET, Breusch–Pagan, White,
  Durbin–Watson and Breusch–Godfrey tests;
- confidence and prediction intervals, forecasts and their errors;
- standardized coefficients, VIFs, studentized residuals and LAD;
- fixed, random and correlated random effects, and first differences;
- 2SLS and 3SLS, logit, probit and average partial effects;
- Poisson and quasi-Poisson, Tobit, censored, truncated and Heckman
  regressions;
- the ADF test;
- every Monte Carlo study of the book.

The full report is in [`parity/PARITY.md`](parity/PARITY.md). Notes on
StatsPAI, in Chinese, are in
[`StatsPAI问题汇总-heiss-using-python-intro-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-heiss-using-python-intro-econometrics-done.md).
The book's own Python scripts are in [`original/`](original/). The R
edition of the same book is in
[`../heiss-using-r-intro-econometrics`](../heiss-using-r-intro-econometrics/).

## Run it

```bash
pip install statspai wooldridge jupytext
python ch15_instrumental_variables.py   # or open notebooks/ch15_instrumental_variables.ipynb
python hp_data.py                       # only for the Stata run: exports the data as .dta
```

**Where the data come from.** The book loads Wooldridge's data sets with the
[`wooldridge`](https://pypi.org/project/wooldridge/) package
(`woo.dataWoo("wage1")`), and so do the scripts, through
[`hp_data.py`](hp_data.py). Chapter 7 also uses `CPS1985` from R's AER
package, which `hp_data.py` downloads once from a fixed commit of
[Rdatasets](https://github.com/vincentarelbundock/Rdatasets).

`python hp_data.py` writes every data set the chapters use as a `.dta`
file into `~/.cache/heiss-data` (or `$HEISS_CACHE`). The do-files in
[`stata/`](stata/) read those files, so both programs see the same numbers.

**Simulations.** Stata and NumPy draw different random numbers. Each chapter
script therefore makes the book's draws with the book's seeds, in the
book's order, and saves them to `<cache>/sim/`. The do-files read those
draws with a small Mata reader, `hp_draws` in
[`stata/hp_setup.do`](stata/hp_setup.do), so the Monte Carlo results of
both programs are exactly the same. Run a chapter script before its
do-file.

The book's sample sizes and numbers of replications are kept. Where the
book calls `smf.ols` 10,000 times, the scripts compute the same simple
regression in closed form, vectorized over the replications. That is
`ols_slr` in [`hpfit.py`](hpfit.py), checked against `sp.regress` on the
first replication.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction: distributions, descriptive statistics, simulation](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 16/16 ✅ |
| 2 | [The simple regression model](ch02_simple_regression.py) | [ipynb](notebooks/ch02_simple_regression.ipynb) | [do](stata/ch02.do) | 23/23 ✅ |
| 3 | [Multiple regression analysis: estimation](ch03_multiple_regression.py) | [ipynb](notebooks/ch03_multiple_regression.ipynb) | [do](stata/ch03.do) | 14/14 ✅ |
| 4 | [Multiple regression analysis: inference](ch04_inference.py) | [ipynb](notebooks/ch04_inference.ipynb) | [do](stata/ch04.do) | 17/17 ✅ |
| 5 | [OLS asymptotics](ch05_asymptotics.py) | [ipynb](notebooks/ch05_asymptotics.ipynb) | [do](stata/ch05.do) | 8/8 ✅ |
| 6 | [Further issues](ch06_further_issues.py) | [ipynb](notebooks/ch06_further_issues.ipynb) | [do](stata/ch06.do) | 24/24 ✅ |
| 7 | [Qualitative regressors](ch07_qualitative.py) | [ipynb](notebooks/ch07_qualitative.ipynb) | [do](stata/ch07.do) | 15/15 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 29/29 ✅ |
| 9 | [Specification and data issues](ch09_specification.py) | [ipynb](notebooks/ch09_specification.ipynb) | [do](stata/ch09.do) | 17/17 ✅ |
| 10 | [Basic regression analysis with time series](ch10_time_series.py) | [ipynb](notebooks/ch10_time_series.ipynb) | [do](stata/ch10.do) | 11/11 ✅ |
| 11 | [Further issues with time series](ch11_time_series_further.py) | [ipynb](notebooks/ch11_time_series_further.ipynb) | [do](stata/ch11.do) | 5/5 ✅ |
| 12 | [Serial correlation and heteroskedasticity in time series](ch12_serial_correlation.py) | [ipynb](notebooks/ch12_serial_correlation.ipynb) | [do](stata/ch12.do) | 15/15 ✅ |
| 13 | [Pooled cross-sections and simple panel data methods](ch13_pooled_panel.py) | [ipynb](notebooks/ch13_pooled_panel.ipynb) | [do](stata/ch13.do) | 9/9 ✅ |
| 14 | [Advanced panel data methods](ch14_panel_methods.py) | [ipynb](notebooks/ch14_panel_methods.ipynb) | [do](stata/ch14.do) | 19/19 ✅ |
| 15 | [Instrumental variables and 2SLS](ch15_instrumental_variables.py) | [ipynb](notebooks/ch15_instrumental_variables.ipynb) | [do](stata/ch15.do) | 13/13 ✅ |
| 16 | [Simultaneous equations models](ch16_simultaneous_equations.py) | [ipynb](notebooks/ch16_simultaneous_equations.ipynb) | [do](stata/ch16.do) | 5/5 ✅ |
| 17 | [Limited dependent variables and sample selection](ch17_limited_dependent.py) | [ipynb](notebooks/ch17_limited_dependent.ipynb) | [do](stata/ch17.do) | 32/32 ✅ |
| 18 | [Advanced time series topics](ch18_advanced_time_series.py) | [ipynb](notebooks/ch18_advanced_time_series.ipynb) | [do](stata/ch18.do) | 13/13 ✅ |

Not covered:

- **Chapter 1's Python tutorial.** These scripts teach the language itself:
  objects, lists, dicts, NumPy, pandas, functions, loops, classes and
  graphics basics. Its statistics scripts are covered: distributions,
  descriptive statistics, confidence intervals, tests and simulations.
- **Chapter 19.** It is about organizing a project: log files and a toy
  `sqrt(1764)` script.
- **The four scripts that download share prices from Yahoo Finance.**
  These are `Import-StockData.py`, `Example-StockData.py`,
  `Example-EffMkts.py` and `Example-ARCH.py`. Yahoo revises its adjusted
  prices, so there is no fixed number to compare with. Example 11.4 and
  the ARCH regression of Example 12.9 are covered with the book's NYSE
  data.
- **Figures that only draw a formula.** The figures of data and of
  simulations are kept.

## Where the StatsPAI code needed care

| Book (statsmodels / linearmodels) | StatsPAI | Stata | Why |
|---|---|---|---|
| `fit(cov_type="HC0")` | `sp.regress(..., robust="hc0")` | `regress`, then `e(V)` × (n−k)/n ([`hc0.ado`](stata/hc0.ado)) | Stata's `robust` is HC1 |
| `fit(cov_type="HAC", cov_kwds={"maxlags": 2})` | `robust="hac", hac_lags=2` | `newey ..., lag(2)`, rescaled by (n−k)/n | statsmodels has no small-sample factor; `hac_small=True` gives Stata's |
| `acorr_breusch_godfrey` | `sp.estat(fit, "bgodfrey", version="fstat")` | auxiliary regression with the first lags set to 0 | the book's manual test drops those rows instead; both are kept |
| `GLSAR(...).iterative_fit()` | `sp.prais(..., method="corc")` | `prais ..., corc` | GLSAR estimates ρ by Yule–Walker, so the book's numbers differ slightly |
| `linear_reset(power=3)` | `sp.estat(fit, "reset", powers=3)` | ŷ² and ŷ³ by hand | `estat ovtest` always uses powers 2–4 |
| `het_white` special form | `sp.estat(fit, "white", variables="fitted")` | n·R² of û² on ŷ and ŷ² | — |
| `IV2SLS(...).fit(cov_type="unadjusted", debiased=True)` | `sp.ivreg("y ~ x + (d ~ z)")` | `ivregress 2sls ..., small` | StatsPAI lists the instrumented regressor last, Stata first: `endog_first` in [`hpfit.py`](hpfit.py) reorders |
| `IV3SLS` | `sp.three_sls` | `reg3` | — |
| `PanelOLS`, `RandomEffects`, `FirstDifferenceOLS` | `sp.panel(method="fe" / "re" / "fd")` | `xtreg, fe` / `xtreg, re` / `regress D.(...)` | StatsPAI orders terms its own way (factor terms first, the squares last); the do-files list them in the same order |
| `FirstDifferenceOLS` with `year` as regressor and `cluster` | regressor `trend` = a copy of `year` | `vce(cluster county)` | StatsPAI 1.47.0 fails on the duplicate column `year` |
| `get_margeff()` | `sp.margins(fit)` | `margins, dydx(*)` with `c.exper##c.exper` | `sp.margins` differentiates through `I(exper**2)`; the book's by-hand APEs treat `exper` and its square separately (both are given) |
| `GenericLikelihoodModel` Tobit and censored regression | `sp.tobit(..., ll=0)`, `sp.intreg` (upper bound `NaN` when censored) | `tobit, ll(0)`, `intreg` | σ is compared on its own (Stata stores var(e) or ln σ) |
| Heckit by hand | the same, plus `sp.heckman(..., method="twostep")` | `heckman ..., twostep` | the corrected standard errors |
| `adfuller(..., regresults=True)` | `sp.regress` of the ADF regression, `sp.unitroot` | `dfuller lgdp, trend lags(1)` | `sp.unitroot` has no regression table |
| `glm(..., family=Poisson()).fit(scale="X2")` | `sp.glm(..., family="poisson", scale="x2")` | `glm ..., family(poisson) scale(x2)` | — |
