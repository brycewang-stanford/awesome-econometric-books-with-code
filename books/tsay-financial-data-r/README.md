# Tsay, *An Introduction to Analysis of Financial Data with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of An Introduction to Analysis of Financial Data with R" width="180" align="right">

Ruey S. Tsay, *An Introduction to Analysis of Financial Data with R*
(Wiley, 2012). The author's R scripts, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): all 133 results identical.** Full report:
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
| 2 | [Linear models for financial time series](ch02_linear_models.py) | [ipynb](notebooks/ch02_linear_models.ipynb) | [do](stata/ch02.do) | 42/42 ✅ |
| 4 | [Asset volatility and volatility models](ch04_volatility.py) | [ipynb](notebooks/ch04_volatility.ipynb) | [do](stata/ch04.do) | 33/33 ✅ |
| 5 | [Applications of volatility models](ch05_correlation_portfolio.py) | [ipynb](notebooks/ch05_correlation_portfolio.ipynb) | [do](stata/ch05.do) | 18/18 ✅ |
| 6 | [High-frequency financial data](ch06_high_frequency.py) | [ipynb](notebooks/ch06_high_frequency.ipynb) | [do](stata/ch06.do) | 11/11 ✅ |
| 7 | [Value at risk and expected shortfall](ch07_risk.py) | [ipynb](notebooks/ch07_risk.ipynb) | [do](stata/ch07.do) | 22/22 ✅ |

Chapter 3 (case studies of financial time series) has no script on the
author's page and is not covered.

How the hard fits are compared:

- `sec5_2_csco`, `sec5_2_cat`, `sec5_2_xp`, `sec5_2_xm` and the correlation
  `sec5_2_cor`: GARCH fits with a flat likelihood, where the default
  difference steps of Stata's `arch` leave its results up to 1e-4 off. The
  do-file takes the last Newton steps from Stata's own estimates with
  smaller difference steps ([`stata/tsfine.ado`](stata/tsfine.ado)).
- `sec5_4_ar1_garch_sstd`, `sec6_8_acd_exp`, `sec6_8_acd_weibull`,
  `sec6_8_acd12_weibull`: models Stata has no command for, checked against
  the same likelihood maximised in Mata (`tsml_fit` in
  [`stata/tsml.do`](stata/tsml.do)). `optimize()` alone leaves the standard
  errors about 1e-3 off, so the last steps and the Hessian come from
  extrapolated central differences.
- `sec2_8_dec_sar`, `sec2_8_dec_sar_nomean`, `sec6_8_acd12_weibull`: the
  observed-information standard errors of `sp.arima` near a unit root and
  of `sp.acd` on tens of thousands of durations were up to 2e-3 off in
  StatsPAI 1.63.0, and that of the skewness in `sec5_4_ar1_garch_sstd`
  1.2e-4. They are compared with the corrected version that follows it.

StatsPAI 1.48.0 removed seven differences of the 1.47.0 run: the CSCO
GARCH now reaches Stata's maximum (`sec5_2_csco`), the trend regression
reaches the maximum (`sec2_6_dsp5_ar2`), the standard error of a small ω is
right (`sec7_3_garch_t`), `n_used` gives Stata's `e(N)` for a differenced
ARIMA (`sec2_6_vix`, `sec2_8_ko`, `sec2_8_ko100`), and
`constraints="positive_variance"` lets the AR(3)–GARCH(1,1) fits reach
Stata's maximum at α + β = 1.0005 (`sec5_4_ar3_garch`,
`sec5_4_ar3_garch_t`; the default still keeps α + β < 1).

StatsPAI 1.48.0 also added what the 1.47.0 run left out: subset ARMA lags
in `sp.arima` (the statsmodels stand-in is gone), the GPH long-memory
estimate, IGARCH and RiskMetrics, APARCH, NGARCH, the skew-t
GARCH and its back-test, the ACD duration models, `sp.mle` for the
geometric size equations, the Hill estimator, GEV, GPD and the extremal
index, and the expected shortfall and multi-day VaR of a GARCH fit. Stata
checks IGARCH and RiskMetrics with `arch` and constraints, the GPH
estimate with a periodogram regression, and the EVT fits and
the size equations with `mlexp`; for APARCH, NGARCH, the skew-t GARCH and
ACD it has no command, and the do-files maximise the same likelihoods in
Mata.

Not covered: `eacf` (StatsPAI 1.48.0 has `sp.eacf`, but Stata has no
extended ACF to check it against); the ARFIMA(1,d,1) of `fracdiff`
(`sp.arfima(x, ar=1, ma=1)`, like Stata's `arfima` an exact-likelihood
fit, takes a few minutes on the 9,845 daily returns, too long for a chapter
script; it gives d = 0.487); the `quantmod` downloads of Chapter 1
(Yahoo, FRED and Google series that are revised or no longer served); the
simulated 15-day VaR (`SimGarcht.R`, R's random numbers); the riskmeasures
of two GPD fits the script uses without fitting; examples whose data are
not among the book's files (the GARCH-M of `sp500.txt`, the realised
volatility of the January–May 2010 TAQ files, and the minimum-variance
portfolio and EWMA correlations, whose return series the script never
defines). Plots are not reproduced.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `arima(x, order=c(3,0,0), fixed=c(NA,0,NA,NA))`; subset MA | `sp.arima(x, order=([1, 3], 0, 0))`, `order=(0, 0, [1, 3, 9])` | R fixes coefficients at zero; StatsPAI and Stata (`ar(1 3)`) list the lags |
| `arima()` standard errors | `sp.arima(..., vce="oim")` | R reports the inverse Hessian; `sp.arima`'s default is OPG |
| `garchFit(~1+garch(1,1))` | `sp.garch(x, vce="oim")`; Stata `arch` with `technique(nr)` and tight tolerances | fGarch starts the variance recursion differently, so the book's numbers differ in the third digit; Stata's default convergence stops short of the maximum |
| `garchFit(~garch(q,0))` | `sp.garch(x, p=0, q=q)` | `sp.garch` counts GARCH terms in `p`, ARCH terms in `q` (Stata's order), the reverse of fGarch |
| `Egarch(x)` (book script) | `sp.garch(x, model="egarch")` | the book writes `a(|e| + t e)`: Nelson's γ = a, θ = a·t |
| `Tgarch11(x)` (book script) | `sp.garch(x, model="gjr")`; Stata `alpha = arch + tarch`, `gamma = −tarch` by `lincom` | Stata puts the threshold term on positive shocks; `sp.garch` has no covariance matrix for the sum |
| `archTest(x, m)` (book script) | `sp.regress` of the squared demeaned series on its lags | no StatsPAI function; `sp.estat(..., "archlm")` gives Engle's T·R² version |
| `predict(m, h)` after `garchFit`; `RMeasure` | `.forecast(h)` (variances), `.value_at_risk(p, horizon=)`, `.expected_shortfall(p, horizon=)` | `p` above 0.5 is the upper tail of a loss, as `RMeasure` |
| `Igarch(x)`, `RMfit(x)` (book scripts) | `sp.garch(x, model="igarch", mean=False, fixed={"omega": 0})` | the defaults of `Igarch` drop the mean and the variance constant; Stata: `arch` with two constraints |
| `garchFit(~1+aparch(1,1))`, `Ngarch(x)` | `sp.garch(x, model="aparch" or "ngarch", presample="rugarch")` | Stata's `aparch()` likelihood is not the sum over its own variances, and Stata has no NGARCH: the reference maximises the likelihood in Mata |
| `garchFit(..., cond.dist="sstd")` | `sp.garch(x, dist="skewt")` | Stata has no skewed t: the likelihood is maximised in Mata |
| `garchFit(~arma(3,0)+garch(1,1))` on the gasoline prices | `sp.garch(..., constraints="positive_variance")` | the maximum has α + β > 1, which the default stationarity constraint excludes; Stata and fGarch ask only for positive variances |
| `acd(x, order, cond.dist)` (book script) | `sp.acd(x, order, dist)` (`presample="tsay"`) | Stata has no ACD command: the likelihood is maximised in Mata |
| `GeoSize(si, sim1)` (book script) | `sp.mle` with the geometric log likelihood | Stata `mlexp` |
| `MASS::polr(..., method="probit")` with factors | `sp.oprobit` with explicit indicators | category 1 is the base, as `polr` codes a factor |
| `arima` `sigma2` | `sig = sqrt(sigma2)`, se by the delta method | Stata reports σ |
| `backtest.R` | refit and forecast at each origin with `sp.arima` | no rolling-origin helper |
