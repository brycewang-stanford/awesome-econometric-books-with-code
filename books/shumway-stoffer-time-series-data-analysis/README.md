# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Time Series: A Data Analysis Approach Using R" width="180" align="right">

Robert H. Shumway and David S. Stoffer, *Time Series: A Data Analysis Approach
Using R* (2nd ed., Chapman & Hall/CRC, 2026).
[Publisher's page](https://www.routledge.com/Time-Series-A-Data-Analysis-Approach-Using-R/Shumway-Stoffer/p/book/9781041031642)
· [authors' code](https://github.com/nickpoison/tsda2). The authors' R code
for Chapters 2–8 is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 144 of 145 results identical, 0 within
1e-2, 1 differs (ARIMA standard errors at an MA unit root, explained
below).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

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
| 4 | [ARMA models](ch04_arma.py) | [ipynb](notebooks/ch04_arma.ipynb) | [do](stata/ch04.do) | 23 ✅ · 1 ❌ |
| 5 | [ARIMA models](ch05_arima.py) | [ipynb](notebooks/ch05_arima.ipynb) | [do](stata/ch05.do) | 31/31 ✅ |
| 6 | [Spectral analysis and filtering](ch06_spectral.py) | [ipynb](notebooks/ch06_spectral.ipynb) | [do](stata/ch06.do) | 11/11 ✅ |
| 7 | [Spectral estimation](ch07_spectral_estimation.py) | [ipynb](notebooks/ch07_spectral_estimation.ipynb) | [do](stata/ch07.do) | 14/14 ✅ |
| 8 | [Additional topics](ch08_additional.py) | [ipynb](notebooks/ch08_additional.ipynb) | [do](stata/ch08.do) | 27/27 ✅ |

Chapter 1 (plots and simulated paths only) is not covered.

Simulated examples (the large-sample ACF, coin tosses, MA(1) estimates over
10,000 series, Section 8.6's Monte Carlo and bootstrap, ...) are drawn once
in NumPy with the book's seed numbers and written to CSV; StatsPAI and Stata
compute from the same draws, so they agree exactly ("✅ given the draw").
R's generator gives the book's printed numbers, which therefore differ.

What the difference is:

- ❌ `ex4_30`: ARMA(3,3) fitted to white noise (the book's example of
  overfitting). The likelihood has several maxima; the do-file starts Stata
  from 21 points ([`arimams.ado`](stata/arimams.ado)) and `sp.arima` runs
  with `n_starts=20, boundary="adopt"`. Both reach log likelihood −1404.4022
  and the same estimates (`ex4_30_b` ✅). The maximum has an MA root on the
  unit circle, where the OPG standard errors are degenerate: those of the
  MA terms and of σ differ (Stata gives 0 for `ma.L3`) and mean nothing on
  either side, as StatsPAI warns.

Stata has no command for the ψ- and π-weights, the theoretical ACF/PACF or
the spectrum of a given ARMA model. The do-files fit `arima` to a dummy
series with every ARMA coefficient fixed by `constraint` and read the
ψ-weights from `irf` and the spectrum from `psdensity`
([`stata/parmaw.ado`](stata/parmaw.ado)); the ACF and PACF follow from the
ψ-weights in Mata. Where a theoretical PACF is zero, both sides return
rounding noise, and those lags are left out. The squared coherence of
Example 7.13 is checked against the Mata port of `mvspec`, extended to two
series. In `ex5_5`, Stata's `tssmooth exponential` stops its search for α at
.3317292; `sp.tssmooth` finds the minimiser of the one-step sum of squares,
.3317013 (8e-5 apart, within the ✅ limit).

Not covered (no Stata counterpart): `auto.arima` (Example 4.31) and `stl`
(Example 3.22) run with `sp.arima(auto=True)` and `sp.stl`, and the lowess
trends (Examples 3.20, 3.21) with `sp.lowess(convention="r")`, but are not
compared: Stata has no automatic order search and no STL, and its `lowess`
has no robustness iterations. APARCH (Example 8.3): `sp.garch(model="aparch")`
fits it, but Stata's `arch, aparch` is not a usable reference (its estimates
do not maximise the likelihood of its own predicted variances). Example
6.12's seasonal moving average is the filter of Example 3.18 (compared
there); its frequency response is a formula. Plots are not reproduced.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `acf1(x)`, `acf2(x)`, `ccf2(x, y)` | `sp.corrgram(x, lags=H, pac="yw")`, `sp.xcorr(x, y, lags=H)` | astsa picks the number of lags (`ceiling(10 + sqrt(n))`, at least `4 * frequency`); `ccf2(x, y)` at lag k is cor(x[t+k], y[t]), Stata's `xcorr x y` at lag −k |
| `sarima(x, p, d, q)` | `sp.arima(x, order=(p, d, q))`; `trend="n"` for `no.constant` | `sarima` includes a constant (a drift when d = 1); its AIC/BIC are R's divided by n, AICc counts the parameters without σ² |
| `sarima` `sigma2` | σ = √σ², compared with Stata's `sigma` | `sp.arima`'s `n` counts the undifferenced series, Stata's `e(N)` the differenced one |
| `ar.yw(x, order=p)` | `sp.ar_yw(x, order_max=p, aic=False)` | `ar.yw` scales the innovation variance by n/(n − p − 1) |
| `HoltWinters(x, beta=FALSE, gamma=FALSE)` | `sp.tssmooth(x, method="exponential", s0=x[0])` | `sp.ets("ANN")` would estimate the initial level by maximum likelihood |
| `ARMAtoMA`, `ARMAtoAR`, `ARMAacf`, `arma.spec` | `sp.arma_to_ma`, `sp.arma_to_ar`, `sp.arma_acf`, `sp.arma_spectrum` | Stata: `arima` with fixed coefficients, then `irf` / `psdensity` |
| `arfima(x, order=c(0,0,q))` (arfima) | `sp.arfima(x, ma=q)` | Stata `arfima` |
| `mvspec(cbind(x, y), kernel=kernel("daniell", 9))` | `sp.cross_spectrum(x, y, spans=19, kernel="daniell", taper=0, fast=True)` | `coherence_threshold` takes L = df/2 (17.9 after padding); the book's C uses L = 19 |
| `ksmooth(t, x, "normal", bandwidth=b)` | `sp.lpoly(degree=0, kernel="gaussian", bandwidth=0.3706506 b)` | `ksmooth` puts the kernel's quartiles at ±b/4 |
| `garchFit(~arma(1,0)+garch(1,1))` (fGarch) | `sp.garch(y, p=1, q=1, ar=1, vce="oim")`; Stata `arch` with OIM | fGarch starts the variance recursion differently, so the book's numbers differ in the third or fourth digit |
| `ssm(y, A=1, ...)` (astsa) | `sp.statespace` with the drift as a second, fixed state | astsa's random `jitter` of the initial variance is left out on both sides |
| `pre.white(x, y, diff=TRUE)` | differencing, `ar.yw` order by AIC, filtering in NumPy; `sp.xcorr` | no prewhitening function |
| `uTAR(x, p1=4, p2=4)` (NTS) | `sp.threshold(..., vce="ols")`; regime regressions with `sp.regress` | `sp.threshold` reports no SSR |
| `mvspec(x, spans, taper)` | `sp.periodogram(x, method="smoothed", spans=..., taper=..., fast=True)`, divided by the frequency | Stata's `pergram` neither detrends, tapers, pads nor smooths: the do-files use a Mata port ([`stata/tsda_mvspec.do`](stata/tsda_mvspec.do)) |
| `spec.ic(x)`, `spec.ic(x, BIC=TRUE)` | `sp.periodogram(detrended x, method="ar", max_order=46, ic="aic" \| "bic")` | `spec.ic` detrends first; `sp.periodogram` does not |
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
