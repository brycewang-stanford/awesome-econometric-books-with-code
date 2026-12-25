# Hansen, *Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Econometrics" width="180" align="right">

Bruce E. Hansen, *Econometrics* (Princeton University Press, 2022;
[free draft and materials](https://users.ssc.wisc.edu/~behansen/econometrics/)).
Every chapter with a Stata program in the author's
[program archive](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip)
(3, 4, 8, 10–12, 14–18, 20, 23–26) is re-estimated with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 754 of 759 results identical, 5 within 1e-2.**
Compared: coefficients, standard errors, N, test statistics, information
criteria, unit-root and cointegration statistics, VAR impulse responses and
variance decompositions, principal components and factor loadings. Full
report: [`parity/PARITY.md`](parity/PARITY.md).

None of the 5 is a wrong number in StatsPAI:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| Stata's `cmmprobit` simulates the choice probabilities (3,000 points), `sp.mprobit` uses quadrature | 2 ⚠️ | Chapter 26 |
| A flat likelihood: the nested logit estimates agree to 4e-4, the log likelihoods to 1e-6 | 1 ⚠️ | Chapter 26 |
| A factor loading close to zero, at the optimizer's tolerance | 1 ⚠️ | Chapter 11 |
| The regression kink has its minimum at a kink of the sum of squares, where the derivative behind the robust standard errors does not exist (coefficients agree to 2e-6, standard errors to 0.2%; both fits start from a grid over the kink point, because the book's starting values stop short of the minimum in both programs) | 1 ⚠️ | Chapter 23 |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python hansen_data.py                     # downloads the data once (about 80 MB)
python ch12_instrumental_variables.py     # or open notebooks/ch12_instrumental_variables.ipynb
```

[`hansen_data.py`](hansen_data.py) downloads the author's
[data archive](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip)
into `~/.cache/hansen-data` (or `$HANSEN_CACHE`). The do-files in
[`stata/`](stata/) read the same cache; Chapter 16 needs `kpss`
(`ssc install kpss`). Each do-file is run from the `stata/` folder.

## Chapters

| Ch. | Topic | What is run | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 3 | [The algebra of least squares](ch03_least_squares_algebra.py) | CPS subsamples, leverage, influence | [ipynb](notebooks/ch03_least_squares_algebra.ipynb) | [do](stata/ch03.do) | 6/6 ✅ |
| 4 | [Least squares regression](ch04_least_squares_regression.py) | Tables 4.1–4.2: HC1–HC3 and clustered SEs | [ipynb](notebooks/ch04_least_squares_regression.ipynb) | [do](stata/ch04.do) | 10/10 ✅ |
| 8 | [Restricted estimation](ch08_restricted_estimation.py) | Constrained LS and efficient minimum distance | [ipynb](notebooks/ch08_restricted_estimation.ipynb) | [do](stata/ch08.do) | 4/4 ✅ |
| 10 | [Resampling methods](ch10_resampling.py) | Tables 10.2–10.4: jackknife, delta method | [ipynb](notebooks/ch10_resampling.ipynb) | [do](stata/ch10.do) | 10/10 ✅ |
| 11 | [Multivariate regression](ch11_multivariate.py) | Principal components, factor analysis | [ipynb](notebooks/ch11_multivariate.ipynb) | [do](stata/ch11.do) | 55 ✅ · 1 ⚠️ |
| 12 | [Instrumental variables](ch12_instrumental_variables.py) | Tables 12.1–12.3, Card, AJR, Angrist–Krueger (180 instruments) | [ipynb](notebooks/ch12_instrumental_variables.ipynb) | [do](stata/ch12.do) | 37/37 ✅ |
| 14 | [Time series](ch14_time_series.py) | AR and ADL models, Newey–West, Granger causality | [ipynb](notebooks/ch14_time_series.ipynb) | [do](stata/ch14.do) | 71/71 ✅ |
| 15 | [Multivariate time series](ch15_multivariate_time_series.py) | VARs, Kilian, Blanchard–Perotti and Blanchard–Quah SVARs | [ipynb](notebooks/ch15_multivariate_time_series.ipynb) | [do](stata/ch15.do) | 299/299 ✅ |
| 16 | [Non-stationary time series](ch16_nonstationary.py) | AR orders, ADF, KPSS, Engle–Granger, VECM, Johansen | [ipynb](notebooks/ch16_nonstationary.ipynb) | [do](stata/ch16.do) | 183/183 ✅ |
| 17 | [Panel data](ch17_panel_data.py) | Pooled, RE, FE, Hausman–Taylor, system GMM | [ipynb](notebooks/ch17_panel_data.ipynb) | [do](stata/ch17.do) | 7/7 ✅ |
| 18 | [Difference in differences](ch18_difference_in_differences.py) | Card–Krueger, Di Tella–Schargrodsky, Bernheim et al. | [ipynb](notebooks/ch18_difference_in_differences.ipynb) | [do](stata/ch18.do) | 50/50 ✅ |
| 20 | [Series regression](ch20_series_regression.py) | Angrist–Lavy class size, polynomial IV | [ipynb](notebooks/ch20_series_regression.ipynb) | [do](stata/ch20.do) | 4/4 ✅ |
| 23 | [Nonlinear least squares](ch23_nonlinear_least_squares.py) | Box–Cox, CES, regression kink | [ipynb](notebooks/ch23_nonlinear_least_squares.ipynb) | [do](stata/ch23.do) | 3 ✅ · 1 ⚠️ |
| 24 | [Quantile regression](ch24_quantile_regression.py) | Tracking and the distribution of test scores | [ipynb](notebooks/ch24_quantile_regression.ipynb) | [do](stata/ch24.do) | 5/5 ✅ |
| 25 | [Binary choice](ch25_binary_choice.py) | Logit, probit, average marginal effects | [ipynb](notebooks/ch25_binary_choice.ipynb) | [do](stata/ch25.do) | 4/4 ✅ |
| 26 | [Multiple choice](ch26_multiple_choice.py) | Conditional and nested logit, multinomial probit | [ipynb](notebooks/ch26_multiple_choice.ipynb) | [do](stata/ch26.do) | 6 ✅ · 3 ⚠️ |

**Speed.** Chapter 26's two multinomial probits take about a minute in
StatsPAI and about six minutes in Stata (simulation with 3,000 points).

Not covered:

- **Chapters with figures or R/MATLAB code only** (2, 5–7, 9, 13, 19, 21, 22,
  27–29): the archive has no Stata program for them.
- **Bootstrap** (Chapters 10, 12, 24): Stata and NumPy resample differently;
  the StatsPAI bootstrap is shown but not compared.
- **Chapter 26, not compared:** the marginal effects after the multinomial
  probits (StatsPAI 1.48.0's `sp.margins` does not take an `sp.mprobit`
  result, and Stata simulates them), and the mixed logit (simulated
  likelihood: the two programs use different draws). The marginal effects
  after the conditional logit, own and cross alternatives, are compared
  (`sp.margins` after `sp.clogit(alt=, case_vars=)`, StatsPAI 1.48.0).
- Graphs, listings and the bootstrap bands of impulse responses.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `i.qob#i.yob`, hundreds of instrument dummies | `C(qob):C(yob)` | with many separate 0/1 columns, `sp.regress` spends minutes to hours in its design checks (see the notes) |
| `ivregress 2sls` (large-sample) | `sp.iv(..., small=False)`, `robust="hc1"` | `sp.iv` defaults to small-sample statistics |
| `newey y x, lag(5)` | `sp.regress(..., robust="hac", hac_lags=5, hac_small=True)` | Stata's `newey` has the N/(N−K) factor |
| `xtset store` without a time variable | `time=` a row number | `sp.panel` needs a time column with unique entity-period pairs |
| `vec, lags(4)`, `vecrank, lags(4)` | `lags=3` | StatsPAI counts lagged differences |
| `xtdpd ..., dgmmiv() lgmmiv() iv(i.year)` | `sp.xtabond(method="system", time_dummies=True, h=2, iv_equation="both")` | |
| `cmclogit ..., casevars()` | `sp.clogit(..., alt=, case_vars=, base=)` (StatsPAI 1.48.0) | the case variables get one coefficient per non-base alternative, named `alt:var` |
| `gen` (float storage) | `.astype("float32")` | ill-conditioned or tied computations inherit the rounding |
