# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of Principles of Econometrics" width="180" align="right">

R. Carter Hill, William E. Griffiths and Guay C. Lim, *Principles of
Econometrics*, 5th edition (Wiley, 2018), with the Stata code of Lee C.
Adkins and R. Carter Hill, *Using Stata for Principles of Econometrics*
(5th ed., Wiley, 2018). Every example of Chapters 2–16 for which the Stata
manual has code is re-estimated with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 1,039 of 1,049 results identical, 9 within 1e-2, 1 differs.** Compared: coefficients, standard errors,
N, test statistics, `lincom`/`nlcom`/`margins` results, summary statistics,
unit-root and cointegration statistics, VAR impulse responses and the
summaries of the Monte Carlo experiments. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

None of the 10 is a wrong number in StatsPAI:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| Stata's `arima` and `arch` stop slightly short of the maximum: StatsPAI's log likelihood is at least as high, and the estimates differ in the 4th–5th digit | 8 ⚠️ | Examples 9.15, 14.2, 14.6–14.8 |
| An ill-conditioned RESET regression (ŷ ≈ 11, so ŷ² and ŷ³ are nearly collinear): the F statistic moves in the 3rd digit with the rounding of ŷ | 1 ⚠️ | Example 6.14 |
| N reported differently (the estimates are identical to 1e-8): `xtreg, be` reports all observations, StatsPAI's `nobs` the groups (the observations are in `model_info["n_rows"]`) | 1 ❌ | Example 15.10 |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python poe_data.py                        # downloads the 158 datasets once (about 5 MB) and draws the Monte Carlo data
python ch05_multiple_regression.py        # or open notebooks/ch05_multiple_regression.ipynb
```

[`poe_data.py`](poe_data.py) downloads the book's data from
[stata.com/texts/s4poe5](https://www.stata.com/texts/s4poe5/) into
`~/.cache/poe5-data` (or `$POE5_CACHE`). It also draws, once and with fixed
seeds, the random numbers of the Monte Carlo experiments: Stata's and
NumPy's generators differ, so both programs read the same draws from a CSV
file and their replications are identical (1,000 replications each; the book
uses 10,000 Stata draws, so its Monte Carlo numbers differ from these). The
do-files in [`stata/`](stata/) read the same cache; they need `ivreg2`
(`ssc install ivreg2`, `ssc install ranktest`) for Chapter 11.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [The simple linear regression model](ch02_simple_linear_regression.py) | 2.3–2.9, Appendices 2A–2B (Monte Carlo) | [ipynb](notebooks/ch02_simple_linear_regression.ipynb) | [do](stata/ch02.do) | 38/38 ✅ |
| 3 | [Interval estimation and hypothesis testing](ch03_interval_estimation_testing.py) | 3.1–3.9, Appendix 3C (coverage) | [ipynb](notebooks/ch03_interval_estimation_testing.ipynb) | [do](stata/ch03.do) | 31/31 ✅ |
| 4 | [Prediction, goodness-of-fit and modeling issues](ch04_prediction_fit_modeling.py) | 4.1–4.12 (Jarque–Bera, influence, log models) | [ipynb](notebooks/ch04_prediction_fit_modeling.ipynb) | [do](stata/ch04.do) | 29/29 ✅ |
| 5 | [The multiple regression model](ch05_multiple_regression.py) | 5.1–5.20, Appendices 5C–5D | [ipynb](notebooks/ch05_multiple_regression.ipynb) | [do](stata/ch05.do) | 50/50 ✅ |
| 6 | [Further inference in the multiple regression model](ch06_further_inference.py) | 6.1–6.20 (F tests, restricted LS, model selection, RESET, collinearity, NLS) | [ipynb](notebooks/ch06_further_inference.ipynb) | [do](stata/ch06.do) | 79 ✅ · 1 ⚠️ |
| 7 | [Using indicator variables](ch07_indicator_variables.py) | 7.1–7.13 (Chow test, LPM, STAR, DiD) | [ipynb](notebooks/ch07_indicator_variables.ipynb) | [do](stata/ch07.do) | 47/47 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | 8.1–8.10 (with `hetregress`), Appendix 8E (Monte Carlo) | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 67/67 ✅ |
| 9 | [Time-series data: stationary variables](ch09_time_series_stationary.py) | 9.2–9.17 (AR, ARDL, lag selection, HAC, NLS/FGLS/ML for AR(1) errors, multipliers) | [ipynb](notebooks/ch09_time_series_stationary.ipynb) | [do](stata/ch09.do) | 228 ✅ · 2 ⚠️ |
| 10 | [Endogenous regressors and moment-based estimation](ch10_endogenous_regressors.py) | 10.1–10.8, appendix data, Appendix 10F (Monte Carlo) | [ipynb](notebooks/ch10_endogenous_regressors.ipynb) | [do](stata/ch10.do) | 55/55 ✅ |
| 11 | [Simultaneous equations models](ch11_simultaneous_equations.py) | 11.1–11.5 (2SLS, `reg3`, LIML, Fuller), appendix Monte Carlo | [ipynb](notebooks/ch11_simultaneous_equations.ipynb) | [do](stata/ch11.do) | 61/61 ✅ |
| 12 | [Time-series data: nonstationary variables](ch12_time_series_nonstationary.py) | 12.1–12.10 (ADF, DF-GLS, Phillips–Perron, Engle–Granger, ECM) | [ipynb](notebooks/ch12_time_series_nonstationary.ipynb) | [do](stata/ch12.do) | 48/48 ✅ |
| 13 | [VEC and VAR models](ch13_var_vec.py) | 13.1–13.2 (ECM, VAR, `varlmar`, `varsoc`, IRF, FEVD) | [ipynb](notebooks/ch13_var_vec.ipynb) | [do](stata/ch13.do) | 157/157 ✅ |
| 14 | [Time-varying volatility and ARCH models](ch14_arch_models.py) | 14.1–14.8 (ARCH, GARCH, T-GARCH, GARCH-in-mean) | [ipynb](notebooks/ch14_arch_models.ipynb) | [do](stata/ch14.do) | 9 ✅ · 6 ⚠️ |
| 15 | [Panel data models](ch15_panel_data.py) | 15.1–15.13, 15.16 (FD, FE, LSDV, cluster SEs, RE, LM and Hausman tests, Mundlak, Hausman–Taylor) | [ipynb](notebooks/ch15_panel_data.ipynb) | [do](stata/ch15.do) | 42 ✅ · 1 ❌ |
| 16 | [Qualitative and limited dependent variables](ch16_qualitative_limited_dv.py) | 16.2–16.17 (probit, logit, IV probit, mlogit, conditional logit, oprobit, Poisson, Tobit, Heckit), Appendix 16D | [ipynb](notebooks/ch16_qualitative_limited_dv.ipynb) | [do](stata/ch16.do) | 98/98 ✅ |

**Speed.** The Monte Carlo chapters are where StatsPAI stands out. Chapter 11's
experiment (2SLS, LIML and two Fuller estimators, 1,000 replications) takes
about 16 seconds in Python and about half an hour in Stata, where `ivreg2` is
called 2,000 times. Chapter 8's (21,000 regressions) takes about 30 seconds
against about 19 minutes. (The Stata runs shared the machine with other
Stata processes, so their times are only indicative.)

Not covered:

- **Bootstrap (Appendix 5D):** Stata and NumPy resample differently; the
  StatsPAI bootstrap is shown but not compared.
- **Monte Carlo designs with N = 5,000 (Appendix 8E, columns 4–5):** left
  out to keep the run short.
- Graphs and the `edit`/`list`/`describe` steps.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `margins, eyex(x)` | `sp.slopes(m, x, slope="eyex")`, `sp.avg_slopes(...)` | same estimates and standard errors |
| `margins, at(x=(...)) expression(exp(xb()))` | `sp.margins_at(m, data, at=..., expression="exp(xb())")`; with `dydx()` or `eyex()`, `sp.margins(..., expression=, variables=, slope=)` | same estimates and delta-method standard errors |
| `cnsreg y x1 x2 x3, c(1)` | `sp.cnsreg("y ~ x1 + x2 + x3", data, constraints="x1 + x2 + x3 = 1")` | restrictions are written as for `sp.test` |
| `asclogit y x, case(id) alternatives(alt)` | `sp.clogit("y ~ x + d1 + d2", data, group="id")` | add a dummy for each non-base alternative |
| `lincom 100*(exper + c.educ#c.exper*16)` | `sp.lincom(m, "100*(exper + 16*_b[educ:exper])")` | an interaction term is written `_b[educ:exper]` |
| `ivregress 2sls y x1 (x2 = z)` | `sp.iv("y ~ x1 + (x2 ~ z)")` | StatsPAI lists the instrumented variable after the exogenous ones; the do-files repost Stata's `e(b)` in that order (`stata/endoglast.ado`) |
| `ivreg2 ..., fuller(1)` | `sp.liml(..., fuller=1)` | `sp.liml` uses N − K by default (Stata's `small`); `small=False` for `ivregress liml` without `small` |
| `reg3 (...) (...), 2sls` | `sp.three_sls(..., method="2sls", dfk=True, small=True)` | Stata turns `dfk` and `small` on for `reg3, 2sls` |
| `hetregress y x, het(z)` / `twostep` | `sp.hetregress(formula=, data=, het="z", method="ml" \| "twostep")` | the two equations (`y` and `lnsigma2`) are compared separately |
| `arch r, arch(1) garch(1) tarch(1)` | `sp.garch(r, p=1, q=1, model="gjr", vce="opg")` | GJR form: α = arch + tarch, γ = −tarch; the do-file converts Stata's estimates (`stata/pgjr.ado`) |
| `xtreg, fe` / `xtreg, re` sigma_u, sigma_e, theta | `r.model_info["sigma_u"]`, `["sigma_e"]`, `["theta"]` (random effects) | StatsPAI 1.48.0 or later for the fixed-effects ones |
| `dfgls x, maxlag(4)` | `sp.unitroot(x, test="dfgls", lags=k, max_lags=4, common_sample=True)` | Stata fits every lag on the common sample of `maxlag` |
| `mlogit y x, baseoutcome(1)` | `sp.mlogit(..., base_value=1)` | `base=` is the position of the base outcome, `base_value=` its value |
| `predict yhat` then powers of `yhat` | `.astype("float32")` | Stata's default storage type is float; ill-conditioned regressions (RESET) inherit the rounding |
| `ln(0)` | `np.log(x.where(x > 0))` | Stata gives a missing value, NumPy −∞ |
