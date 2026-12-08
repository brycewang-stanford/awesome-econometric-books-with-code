# Tsay, *An Introduction to Analysis of Financial Data with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of An Introduction to Analysis of Financial Data with R" width="180" align="right">

Ruey S. Tsay, *An Introduction to Analysis of Financial Data with R*
(Wiley, 2012). The author's R scripts, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 97 of 105 results identical, 6
within 1e-2, 2 differ (both explained: `sp.garch` stops on the α + β = 1
boundary).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python ts_data.py              # downloads the book's data once
python ch04_volatility.py      # or open notebooks/ch04_volatility.ipynb
```

**Where the data come from.** Tsay publishes the data and R scripts of each
chapter on his Chicago Booth page,
<https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r>.
[`ts_data.py`](ts_data.py) downloads the chapters' data archives once into
`~/.cache/tsay-data` (or `$TSAY_CACHE`) and writes CSV copies there for the
Stata reference runs in [`stata/`](stata/) (`python ts_data.py` before the
do-files). The author's scripts and his helper functions (`archTest.R`,
`garchM.R`, `Egarch.R`, `Tgarch11.R`, `RMeasure.R`, `backtest.R`, ...) are
kept unchanged in [`original/`](original/).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Financial data and their properties](ch01_financial_data.py) | [ipynb](notebooks/ch01_financial_data.ipynb) | [do](stata/ch01.do) | 7/7 ✅ |
| 2 | [Linear models for financial time series](ch02_linear_models.py) | [ipynb](notebooks/ch02_linear_models.ipynb) | [do](stata/ch02.do) | 39 ✅ · 2 ⚠️ |
| 4 | [Asset volatility and volatility models](ch04_volatility.py) | [ipynb](notebooks/ch04_volatility.ipynb) | [do](stata/ch04.do) | 23 ✅ · 3 ⚠️ |
| 5 | [Applications of volatility models](ch05_correlation_portfolio.py) | [ipynb](notebooks/ch05_correlation_portfolio.ipynb) | [do](stata/ch05.do) | 13 ✅ · 1 ⚠️ · 2 ❌ |
| 6 | [High-frequency financial data](ch06_high_frequency.py) | [ipynb](notebooks/ch06_high_frequency.ipynb) | [do](stata/ch06.do) | 4/4 ✅ |
| 7 | [Value at risk and expected shortfall](ch07_risk.py) | [ipynb](notebooks/ch07_risk.ipynb) | [do](stata/ch07.do) | 11/11 ✅ |

Chapter 3 (case studies of financial time series) has no script on the
author's page and is not covered.

What the differences are:

- ❌ `sec5_4_ar3_garch`, `sec5_4_ar3_garch_t`: **StatsPAI difference** —
  Stata's maximum has α + β = 1.0005; `sp.garch` enforces α + β < 1 and
  stops on the boundary at a point 7 log-likelihood units below the best
  one there.
- ⚠️ the six others (`sec2_8_dec_sar`, `sec2_8_dec_sar_nomean`,
  `sec4_7_garchm`, `sec4_8_egarch`, `sec4_9_gjr`, `sec5_2_cor`): GARCH and
  seasonal ARIMA fits with the same log likelihood on both sides, where the
  likelihood is flat; estimates differ by at most 1.4e-4 and
  numerical-Hessian standard errors by at most 1e-3 (relative).

StatsPAI 1.48.0 removed five differences of the 1.47.0 run: the CSCO
GARCH now reaches Stata's maximum (`sec5_2_csco`), the trend regression
reaches the maximum (`sec2_6_dsp5_ar2`), the standard error of a small ω is
right (`sec7_3_garch_t`), and `n_used` gives Stata's `e(N)` for a
differenced ARIMA (`sec2_6_vix`, `sec2_8_ko`, `sec2_8_ko100`).

Not covered (no StatsPAI counterpart, listed in the notes on StatsPAI):
IGARCH, APARCH, NGARCH and RiskMetrics; skew-t GARCH (`cond.dist="sstd"`);
the ACD duration models and the geometric size equations of Chapter 6;
the Hill estimator, GEV, GPD and peaks-over-threshold of Chapter 7. Also
left out: the `quantmod` downloads of Chapter 1 (Yahoo, FRED and Google
series that are revised or no longer served); the simulated 15-day VaR
(`SimGarcht.R`); examples whose data are not among the book's files (the
GARCH-M of `sp500.txt`, the realised volatility of the January–May 2010
TAQ files, and the minimum-variance portfolio and EWMA correlations, whose
return series the script never defines). Plots are not reproduced.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `arima(x, order=c(p,0,0), fixed=...)`; subset MA | statsmodels `SARIMAX` with lag lists (`sm_fit` in [`tsfit.py`](tsfit.py)) | `sp.arima` takes the orders as integers only |
| `arima()` standard errors | `sp.arima(..., vce="oim")` | R reports the inverse Hessian; `sp.arima`'s default is OPG |
| `garchFit(~1+garch(1,1))` | `sp.garch(x, vce="oim")`; Stata `arch` with `technique(nr)` and tight tolerances | fGarch starts the variance recursion differently, so the book's numbers differ in the third digit; Stata's default convergence stops short of the maximum |
| `garchFit(~garch(q,0))` | `sp.garch(x, p=0, q=q)` | `sp.garch` counts GARCH terms in `p`, ARCH terms in `q` (Stata's order), the reverse of fGarch |
| `Egarch(x)` (book script) | `sp.garch(x, model="egarch")` | the book writes `a(|e| + t e)`: Nelson's γ = a, θ = a·t |
| `Tgarch11(x)` (book script) | `sp.garch(x, model="gjr")`; Stata `alpha = arch + tarch`, `gamma = −tarch` by `lincom` | Stata puts the threshold term on positive shocks; `sp.garch` has no covariance matrix for the sum |
| `archTest(x, m)` (book script) | `sp.regress` of the squared demeaned series on its lags | no StatsPAI function; `sp.estat(..., "archlm")` gives Engle's T·R² version |
| `predict(m, h)` after `garchFit`; `RMeasure` | `.forecast(h)` (variances), `.value_at_risk()`, ES by its formula | `sp.garch` has no expected shortfall or multi-day VaR |
| `MASS::polr(..., method="probit")` with factors | `sp.oprobit` with explicit indicators | category 1 is the base, as `polr` codes a factor |
| `arima` `sigma2` | `sig = sqrt(sigma2)`, se by the delta method | Stata reports σ |
| `backtest.R` | refit and forecast at each origin with `sp.arima` | no rolling-origin helper |
