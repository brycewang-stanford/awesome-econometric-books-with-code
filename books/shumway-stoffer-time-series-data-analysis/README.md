# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Time Series: A Data Analysis Approach Using R" width="180" align="right">

Robert H. Shumway and David S. Stoffer, *Time Series: A Data Analysis Approach
Using R* (2nd ed., Chapman & Hall/CRC, 2026).
[Publisher's page](https://www.routledge.com/Time-Series-A-Data-Analysis-Approach-Using-R/Shumway-Stoffer/p/book/9781041031642)
· [authors' code](https://github.com/nickpoison/tsda2). The authors' R code
for Chapters 2–8 is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 119 of 123 results identical, 1 within 1e-2, 3 differ
(each one explained; 2 are StatsPAI problems: GARCH standard errors when ω is
tiny, and ARIMA standard errors at an MA unit root).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-shumway-stoffer-time-series-data-analysis-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-shumway-stoffer-time-series-data-analysis-done.md).

The 5th edition of the authors' larger book is ported in
[`../shumway-stoffer-time-series/`](../shumway-stoffer-time-series/); many
examples are the same computation, and this port reuses its helpers (the
Mata port of `mvspec`, the export programs), but its scripts, do-files and
parity run stand on their own.

## Run it

```bash
pip install -r ../../requirements.txt
python tsda_data.py          # downloads the data once into ~/.cache/tsda-data (or $TSDA_CACHE)
python ch05_arima.py         # or open notebooks/ch05_arima.ipynb
```

For the Stata reference: `python tsda_data.py` writes CSV copies of the
series the do-files read; run the chapter's Python script first (it writes
the simulated draws to `<cache>/sim/`), then `cd stata` and `do chNN.do`.
`python ../../tools/compare.py .` rebuilds the parity report.

```python
from tsda_data import read
jj = read("jj")          # Johnson & Johnson quarterly earnings, indexed by R's time (1960.0, 1960.25, ...)
```

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Correlation and stationary time series](ch02_correlation.py) | [ipynb](notebooks/ch02_correlation.ipynb) | [do](stata/ch02.do) | 10/10 ✅ |
| 3 | [Time series regression and EDA](ch03_regression.py) | [ipynb](notebooks/ch03_regression.ipynb) | [do](stata/ch03.do) | 28/28 ✅ |
| 4 | [ARMA models](ch04_arma.py) | [ipynb](notebooks/ch04_arma.ipynb) | [do](stata/ch04.do) | 16 ✅ · 1 ❌ |
| 5 | [ARIMA models](ch05_arima.py) | [ipynb](notebooks/ch05_arima.ipynb) | [do](stata/ch05.do) | 23 ✅ · 1 ❌ |
| 6 | [Spectral analysis and filtering](ch06_spectral.py) | [ipynb](notebooks/ch06_spectral.ipynb) | [do](stata/ch06.do) | 8/8 ✅ |
| 7 | [Spectral estimation](ch07_spectral_estimation.py) | [ipynb](notebooks/ch07_spectral_estimation.ipynb) | [do](stata/ch07.do) | 13/13 ✅ |
| 8 | [Additional topics](ch08_additional.py) | [ipynb](notebooks/ch08_additional.ipynb) | [do](stata/ch08.do) | 21 ✅ · 1 ⚠️ · 1 ❌ |

Chapter 1 (plots and simulated paths only) is not covered.

Simulated examples (the large-sample ACF, coin tosses, MA(1) estimates over
10,000 series, Section 8.6's Monte Carlo and bootstrap, ...) are drawn once
in NumPy with the book's seed numbers and written to CSV; StatsPAI and Stata
compute from the same draws, so they agree exactly ("✅ given the draw").
R's generator gives the book's printed numbers, which therefore differ.

What the differences are:

- ❌ `ex8_2`: **StatsPAI difference** — AR(1)–GARCH(1,1) with *t* errors for
  the DJIA: the estimates agree to 2e-5, but ω is 1.6e-6, below the step of
  `sp.garch`'s numerical Hessian in 1.47, so its standard error is 6.3e-14
  (Stata 4.5e-7) and those of α₁ and β₁ are 6% and 24% too small. On the
  returns in percent (`ex8_2_pct`) everything agrees. Fixed on StatsPAI main.
- ⚠️ `ex8_1`: the same problem, smaller: ARCH(1) for GNP growth, ω = 7.3e-5,
  standard errors up to 5e-4 off (relative); `ex8_1_pct` agrees.
- ❌ `ex4_30`: **StatsPAI difference** — ARMA(3,3) fitted to white noise (the
  book's example of overfitting). The estimates agree to 3.5e-5 once Stata is
  restarted from StatsPAI's estimates (from its own start Stata stops at a
  lower maximum, log likelihood −1411.30 against −1404.45). The maximum has an
  MA root of modulus 1.0000, where the OPG standard errors are degenerate:
  Stata gives 0 for `ma.L3`, StatsPAI 0.4–1.4 for the MA terms and 0.72 for
  σ (Stata 0.026).
- ❌ `ex5_5`: different definitions — `HoltWinters` (and Stata's
  `tssmooth exponential` with `s0` = x₁) fixes the initial level at x₁ and
  chooses α by the one-step sum of squares (α = .3317); `sp.ets("ANN")`
  estimates the initial level with α by maximum likelihood (α = .3145) and
  cannot fix the level.

Not covered (no StatsPAI counterpart in 1.47, listed in the notes on
StatsPAI): ψ- and π-weights and the theoretical ACF/PACF (`ARMAtoMA`,
`ARMAtoAR`, `ARMAacf`; on StatsPAI main); conditional-sum-of-squares
estimation (Example 4.28's Gauss–Newton is reproduced in NumPy and checked
against `arima, condition`); theoretical ARMA spectra (`arma.spec`); lowess
trends (Example 3.20); coherence and cross-spectra (Example 7.13); APARCH
(Example 8.3); ARFIMA (Examples 8.6, 8.7). Run but not compared, because
Stata has no counterpart: `stl` (Example 3.22) and `auto.arima`
(Example 4.31). Example 6.12's seasonal moving average is the filter of
Example 3.18 (compared there); its frequency response is a formula. Plots
are not reproduced.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `acf1(x)`, `acf2(x)`, `ccf2(x, y)` | `sp.corrgram(x, lags=H, pac="yw")`, `sp.xcorr(x, y, lags=H)` | astsa picks the number of lags (`ceiling(10 + sqrt(n))`, at least `4 * frequency`); `ccf2(x, y)` at lag k is cor(x[t+k], y[t]), Stata's `xcorr x y` at lag −k |
| `sarima(x, p, d, q)` | `sp.arima(x, order=(p, d, q))`; `trend="n"` for `no.constant` | `sarima` includes a constant (a drift when d = 1); its AIC/BIC are R's divided by n, AICc counts the parameters without σ² |
| `sarima` `sigma2` | σ = √σ², compared with Stata's `sigma` | `sp.arima`'s `n` counts the undifferenced series, Stata's `e(N)` the differenced one |
| `ar.yw(x, order=p)` | `sp.corrgram` + the Yule–Walker equations ([`tsdafit.py`](tsdafit.py)) | `ar.yw` scales the innovation variance by n/(n − p − 1) |
| `HoltWinters(x, beta=FALSE, gamma=FALSE)` | `sp.ets(x, "ANN")` | a different estimator (see `ex5_5`) |
| `ksmooth(t, x, "normal", bandwidth=b)` | `sp.lpoly(degree=0, kernel="gaussian", bandwidth=0.3706506 b)` | `ksmooth` puts the kernel's quartiles at ±b/4 |
| `garchFit(~arma(1,0)+garch(1,1))` (fGarch) | `sp.garch(y, p=1, q=1, ar=1, vce="oim")`; Stata `arch` with OIM | fGarch starts the variance recursion differently, so the book's numbers differ in the third or fourth digit |
| `ssm(y, A=1, ...)` (astsa) | `sp.statespace` with the drift as a second, fixed state | astsa's random `jitter` of the initial variance is left out on both sides |
| `pre.white(x, y, diff=TRUE)` | differencing, `ar.yw` order by AIC, filtering in NumPy; `sp.xcorr` | no prewhitening function |
| `uTAR(x, p1=4, p2=4)` (NTS) | `sp.threshold(..., vce="ols")`; regime regressions with `sp.regress` | `sp.threshold` reports no SSR |
| `mvspec(x, spans, taper)` | `sp.periodogram(x, method="smoothed", spans=..., taper=..., fast=True)`, divided by the frequency | Stata's `pergram` neither detrends, tapers, pads nor smooths: the do-files use a Mata port ([`stata/tsda_mvspec.do`](stata/tsda_mvspec.do)) |
| `spec.ic(x)` | `sp.periodogram(detrended x, method="ar", max_order=46)`; BIC from the innovation variances | `sp.periodogram` chooses by AIC only |
| `lm(x ~ ...)` with as many coefficients as observations | `sp.regress(..., coef_only=True)` | `sp.regress` refuses zero residual degrees of freedom otherwise |

## Data

**Where the data come from.** Every data set of the book is in the authors' R
package astsa. [`tsda_data.py`](tsda_data.py) downloads the package source
(`astsa_2.5.11.tar.gz`) that the authors commit in
<https://github.com/nickpoison/astsa>, pinned to commit `8be6b78`, unpacks its
76 `data/*.rda` files and reads them with the `rdata` package (no R needed).
Time series keep their dates: `read()` returns a DataFrame indexed by R's
`time(x)`, with the frequency in `df.attrs["frequency"]`; `xts` series are
indexed by date.

28 of the 76 appear in the book's code, most often `soi`, `varve`, `rec`,
`cmort`, `gnp`, `djia`, `flu`, `tempr`, `part`, `salmon`, `gtemp_land`,
`cardox`, `Lynx`, `unemp`, `birth`, `econ5`; the others are `USpop20`, `Hare`,
`hor`, `gdp`, `fmri1`, `jj`, `lap`, `GDP`, `GNP`, `Months`, `chicken`,
`gtemp_ocean`. `python tsda_data.py` lists all 76 with their sizes.

## Original code

[`original/`](original/): `Rcode.md`, the R code of every example in the
book (8 chapters, about 80 examples), from the authors' repository
[nickpoison/tsda2](https://github.com/nickpoison/tsda2) pinned to commit
`908f8c2`, with its GPL-3 `LICENSE`. Refresh with
`python tools/fetch_original.py books/shumway-stoffer-time-series-data-analysis`.

## Gaps

- `gtemp.month` (monthly global temperatures, not used in the book's code)
  cannot be read without R: its `names` attribute is shorter than its list
  of columns, which `rdata` refuses.
- Some examples need other R packages (`xts`, `fGarch`, `NTS`, `arfima`,
  `forecast`, `tseries`); their data all come from astsa.
