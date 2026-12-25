# Brooks, *Introductory Econometrics for Finance* — in StatsPAI

<img src="cover.jpg" alt="Cover of Introductory Econometrics for Finance" width="180" align="right">

Chris Brooks, *Introductory Econometrics for Finance* (4th ed., Cambridge
University Press, 2019), as worked in its companion *Python Guide to
Introductory Econometrics for Finance* (Ran Tao and Chris Brooks, 2019).
The guide's code uses statsmodels, linearmodels and arch. Here every
example of the guide that produces a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 123 of 129 results identical; 2 more differ by less
than 1e-2 and 4 by more. Three of the four are rows of the ARMA(p, q) grid,
where the likelihoods of the larger models have several maxima and Stata,
started from 31 points, finds higher ones than `sp.arima` in 8 of 36
models. The fourth is an EGARCH standard error (the likelihood has kinks,
which Stata's numerical Hessian steps across).** Compared: coefficients, standard errors, N, F, Wald,
LM and χ² tests, summary statistics, correlations, principal components,
quantile regressions, diagnostic and stability tests, recursive estimates,
ARMA estimates, forecasts and information criteria, exponential smoothing, 2SLS and GMM, VAR
lag-order criteria, Granger tests, impulse responses and variance
decompositions, unit-root and Johansen tests, VECM estimates, ARCH LM
tests, GARCH, EGARCH and GJR models and their variance forecasts,
Markov-switching estimates, panel, logit and probit models with marginal
effects, the Monte Carlo and bootstrap studies, Fama–MacBeth estimates,
value-at-risk figures, Hill and GPD tail estimates. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

Chapters are numbered as in the *Python Guide*, which follows the
textbook's order. Results are named after the guide's chapter and section
(`sec10_4_newey` is the Newey–West regression of Chapter 10).

## Run it

```bash
pip install statspai jupytext
python bf_data.py                   # downloads the data once (about 4 MB)
python ch19_volatility.py           # or open notebooks/ch19_volatility.ipynb
```

**Where the data come from.** The publisher's companion site
(cambridge.org/brooks4) needs a login. The guide's code and its Excel
files are also in a public GitHub copy,
[alokswaincontact/financial-econometrics-in-python](https://github.com/alokswaincontact/financial-econometrics-in-python).
[`bf_data.py`](bf_data.py) downloads the files from a fixed commit of
that repository into `~/.cache/brooks-data` (or `$BROOKS_CACHE`). It
reads the old `.xls` workbooks with a small reader of its own (pandas
needs xlrd for them, which is not a dependency here), and it writes each
sheet as a `.dta` file for the do-files in [`stata/`](stata/). Chapter
23 writes its random draws to `<cache>/sim/`, and `stata/ch23.do` reads
them, so both programs compute from the same numbers. Run the chapter
script before its do-file. The guide's own code is in
[`original/`](original/).

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Data management](ch02_data_management.py) | summary statistics of two fund managers, correlations, an IRR, UK house prices | [ipynb](notebooks/ch02_data_management.ipynb) | [do](stata/ch02.do) | 6/6 ✅ |
| 3 | [Simple linear regression](ch03_simple_regression.py) | S&P 500 spot on futures, levels and returns | [ipynb](notebooks/ch03_simple_regression.ipynb) | [do](stata/ch03.do) | 2/2 ✅ |
| 4 | [Hedging revisited](ch04_hedging_tests.py) | F tests of a unit hedge ratio | [ipynb](notebooks/ch04_hedging_tests.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 5 | [The CAPM](ch05_capm.py) | Ford's beta, test of β = 1 | [ipynb](notebooks/ch05_capm.ipynb) | [do](stata/ch05.do) | 2/2 ✅ |
| 6 | [Multiple hypothesis tests](ch06_multiple_tests.py) | joint F test | [ipynb](notebooks/ch06_multiple_tests.ipynb) | [do](stata/ch06.do) | 1/1 ✅ |
| 7 | [APT-style model and stepwise regression](ch07_apt_stepwise.py) | Microsoft on macro factors, the guide's forward selection | [ipynb](notebooks/ch07_apt_stepwise.ipynb) | [do](stata/ch07.do) | 4/4 ✅ |
| 8 | [Quantile regression](ch08_quantile_regression.py) | the CAPM at the median and nine deciles | [ipynb](notebooks/ch08_quantile_regression.ipynb) | [do](stata/ch08.do) | 10/10 ✅ |
| 9 | [Principal components](ch09_principal_components.py) | six Treasury yields: eigenvalues, loadings | [ipynb](notebooks/ch09_principal_components.ipynb) | [do](stata/ch09.do) | 2/2 ✅ |
| 10 | [Diagnostic tests](ch10_diagnostic_tests.py) | Breusch–Pagan, White and Newey–West SEs, Durbin–Watson, Breusch–Godfrey, Jarque–Bera, outlier dummies, RESET, Chow, CUSUM, recursive estimates | [ipynb](notebooks/ch10_diagnostic_tests.ipynb) | [do](stata/ch10.do) | 13/13 ✅ |
| 11 | [ARMA models](ch11_arma.py) | correlogram, ARMA(1,1), AIC/SBIC of 36 ARMA(p, q) | [ipynb](notebooks/ch11_arma.ipynb) | [do](stata/ch11.do) | 6/9 ✅ · 3 ❌ |
| 12 | [Forecasting with ARMA](ch12_arma_forecasting.py) | AR(2), static and dynamic forecasts, RMSE | [ipynb](notebooks/ch12_arma_forecasting.ipynb) | [do](stata/ch12.do) | 8/8 ✅ |
| 13 | [Exponential smoothing](ch13_exponential_smoothing.py) | simple exponential smoothing, Stata's version and the ETS model | [ipynb](notebooks/ch13_exponential_smoothing.ipynb) | [do](stata/ch13.do) | 1/2 ✅ · 1 ⚠️ |
| 14 | [Simultaneous equations](ch14_simultaneous_equations.py) | inflation and stock returns by 2SLS | [ipynb](notebooks/ch14_simultaneous_equations.ipynb) | [do](stata/ch14.do) | 2/2 ✅ |
| 15 | [GMM](ch15_gmm.py) | the same equations by GMM, robust SEs | [ipynb](notebooks/ch15_gmm.ipynb) | [do](stata/ch15.do) | 2/2 ✅ |
| 16 | [VAR models](ch16_var.py) | three exchange rates: VAR(2), lag order, Granger, IRFs, FEVD in two orderings | [ipynb](notebooks/ch16_var.ipynb) | [do](stata/ch16.do) | 9/9 ✅ |
| 17 | [Unit roots](ch17_unit_roots.py) | ADF and DF-GLS for house prices | [ipynb](notebooks/ch17_unit_roots.ipynb) | [do](stata/ch17.do) | 4/4 ✅ |
| 18 | [Cointegration](ch18_cointegration.py) | Engle–Granger and ECMs for spot and futures; Johansen tests and a VECM for six yields | [ipynb](notebooks/ch18_cointegration.ipynb) | [do](stata/ch18.do) | 14/14 ✅ |
| 19 | [Volatility](ch19_volatility.py) | ARCH LM test, GARCH, EGARCH and GJR, static and dynamic variance forecasts | [ipynb](notebooks/ch19_volatility.ipynb) | [do](stata/ch19.do) | 8/10 ✅ · 1 ⚠️ · 1 ❌ |
| 20 | [Seasonality and regime switching](ch20_seasonality.py) | January effect, two-state Markov switching | [ipynb](notebooks/ch20_seasonality.ipynb) | [do](stata/ch20.do) | 4/4 ✅ |
| 21 | [Panel data](ch21_panel_data.py) | returns on betas: pooled, fixed and random effects | [ipynb](notebooks/ch21_panel_data.ipynb) | [do](stata/ch21.do) | 4/4 ✅ |
| 22 | [Limited dependent variables](ch22_limited_dependent.py) | MSc failures: LPM, logit, probit, marginal effects | [ipynb](notebooks/ch22_limited_dependent.ipynb) | [do](stata/ch22.do) | 5/5 ✅ |
| 23 | [Simulation methods](ch23_simulation.py) | Dickey–Fuller critical values, an Asian option, a GARCH bootstrap of the MCRR | [ipynb](notebooks/ch23_simulation.ipynb) | [do](stata/ch23.do) | 6/6 ✅ |
| 24 | [Fama–MacBeth](ch24_fama_macbeth.py) | four factors in 25 size/value portfolios | [ipynb](notebooks/ch24_fama_macbeth.ipynb) | [do](stata/ch24.do) | 2/2 ✅ |
| 25 | [Value at risk](ch25_var.py) | normal and historical VaR, the guide's and Hill's tail estimators, GPD | [ipynb](notebooks/ch25_var.ipynb) | [do](stata/ch25.do) | 6/6 ✅ |

What the differences are:

- ❌ `sec11_3_ar3`, `sec11_3_ar4`, `sec11_3_ar5`: the AIC and SBIC of the
  ARMA(p, q) grid. The likelihoods of the larger models have several
  maxima, and Stata's `arima` from its own start stops at a lower one in 17
  of the 35 models, so the do-file starts it from 31 points
  ([`arimams.ado`](stata/arimams.ado)). 28 of the 36 models agree. In the
  other 8 **`sp.arima` stops at a lower maximum**, in five of them by 14 to
  18 in log likelihood (ARMA(3,4), (4,4), (4,5), (5,3), (5,5)). This is
  fixed in StatsPAI after 1.63.0 (`boundary="adopt"` returns the highest
  maximum); the chapter will be rerun on that release.
- ⚠️ `sec13_1_ses`: the sum of squares of simple exponential smoothing is
  flat in the smoothing constant; Stata's search stops 1e-4 (relative)
  from the minimum that `sp.tssmooth` finds. The sums of squares agree to
  1e-8, the forecasts to 5e-5.
- ❌ `sec19_2_egarch`, ⚠️ `sec19_2_gjr`: estimates and log likelihoods
  agree to 1e-5; the robust standard errors differ by up to 1% (EGARCH)
  and 4e-4 (GJR). The likelihoods have kinks (|z|, the threshold term):
  Stata's numerical Hessian steps across them, StatsPAI's holds the sign of
  each shock fixed. The OPG matrices agree to 1e-6.

**How the numbers compare with the guide's.** Where the guide's code
differs from the textbook's method or from the Stata command, the scripts
follow the code and say so. The differences that recur:

- statsmodels and linearmodels choose other small-sample scalings in a few
  places: robust standard errors of logit and probit (`HC1` scales by
  n/(n − k), Stata by n/(n − 1)), pooled OLS and IV standard errors
  (divisor n). Each script states the factor.
- Some of the guide's code does something other than what its text says:
  it re-fits the AR(2) on the whole sample before its "out-of-sample"
  forecasts (Chapter 12); its Chow test puts January 1996 in both
  subsamples (Chapter 10); its second ECM uses the current log levels, not
  lags (Chapter 18). The scripts reproduce the code and add the standard
  version where it differs.
- Its forward selection (Chapter 7) and its "Hill estimator" (Chapter 25,
  with the worst return as the reference order statistic) are the guide's
  own procedures and are written out as such. Hill's (1975) estimator
  (`sp.hill`) and the GPD fit (`sp.gpd_fit`) are added next to them.
- The Johansen statistics printed in the guide come from an earlier copy
  of the yield data than the published `fred.xls`.

Not covered:

- The Python lessons of Chapter 2 (variables, loops, functions) and the
  graphs that only show the data.
- The guide's rolling re-estimation of the GARCH model for each of 700
  static forecasts (Chapter 19): the forecasts here keep the estimates of
  the estimation sample fixed, as Stata's `predict` does.
- The Monte Carlo studies run fewer replications than the guide's (2,000
  Dickey–Fuller samples instead of 50,000, 10,000 option paths instead of
  50,000) so that the draws shared with Stata stay small.
- The textbook's event study and its other Stata- and EViews-only
  examples, which the *Python Guide* does not have.
