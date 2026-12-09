# Cryer and Chan, *Time Series Analysis with Applications in R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Time Series Analysis with Applications in R" width="180" align="right">

Jonathan D. Cryer and Kung-Sik Chan, *Time Series Analysis with Applications
in R* (2nd ed., Springer, 2008).
[Authors' book page](https://homepage.stat.uiowa.edu/~kchan/TSA.htm)
· R package [TSA](https://cran.r-project.org/package=TSA)

The authors' R scripts (`chap3.R`, `chap6.R`–`chap15.R`) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) 1.48.0 and checked
against Stata 18, one number at a time.

**Parity with Stata: 142 of 147 results identical, 2 within 1e-2, 3 differ
(all three GARCH results, each one explained: a StatsPAI local maximum and
its log likelihood, and one case where Stata's standard errors are off).**
Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install -r ../../requirements.txt
python tsa_data.py             # downloads the data once and writes CSV copies for Stata
python ch06_specification.py   # or open notebooks/ch06_specification.ipynb
```

For the Stata reference run, run a chapter's script before its do-file:
the series the book draws with R's random numbers (Chapters 7, 11–14) are
drawn here with NumPy and written to `~/.cache/tsa-data/sim/` (or
`$TSA_CACHE/sim/`), where the do-file reads them. Then, from
[`stata/`](stata/), `stata-mp -b do ch06.do`, and from the repository root
`python tools/compare.py books/cryer-chan-time-series`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Trends](ch03_trends.py) | [ipynb](notebooks/ch03_trends.ipynb) | [do](stata/ch03.do) | 6/6 ✅ |
| 5 | [Models for nonstationary time series](ch05_nonstationary.py) | [ipynb](notebooks/ch05_nonstationary.ipynb) | [do](stata/ch05.do) | 1/1 ✅ |
| 6 | [Model specification](ch06_specification.py) | [ipynb](notebooks/ch06_specification.ipynb) | [do](stata/ch06.do) | 24/24 ✅ |
| 7 | [Parameter estimation](ch07_estimation.py) | [ipynb](notebooks/ch07_estimation.ipynb) | [do](stata/ch07.do) | 19/19 ✅ |
| 8 | [Model diagnostics](ch08_diagnostics.py) | [ipynb](notebooks/ch08_diagnostics.ipynb) | [do](stata/ch08.do) | 10/10 ✅ |
| 9 | [Forecasting](ch09_forecasting.py) | [ipynb](notebooks/ch09_forecasting.ipynb) | [do](stata/ch09.do) | 4/4 ✅ |
| 10 | [Seasonal models](ch10_seasonal.py) | [ipynb](notebooks/ch10_seasonal.ipynb) | [do](stata/ch10.do) | 12/12 ✅ |
| 11 | [Time series regression models](ch11_regression.py) | [ipynb](notebooks/ch11_regression.ipynb) | [do](stata/ch11.do) | 12 ✅ · 1 ⚠️ |
| 12 | [Models of heteroscedasticity (GARCH)](ch12_garch.py) | [ipynb](notebooks/ch12_garch.ipynb) | [do](stata/ch12.do) | 19 ✅ · 1 ⚠️ · 3 ❌ |
| 13 | [Introduction to spectral analysis](ch13_spectral.py) | [ipynb](notebooks/ch13_spectral.ipynb) | [do](stata/ch13.do) | 9/9 ✅ |
| 14 | [Estimating the spectrum](ch14_spectral_estimation.py) | [ipynb](notebooks/ch14_spectral_estimation.ipynb) | [do](stata/ch14.do) | 18/18 ✅ |
| 15 | [Threshold models](ch15_threshold.py) | [ipynb](notebooks/ch15_threshold.ipynb) | [do](stata/ch15.do) | 8/8 ✅ |

What the differences are:

- ❌ `ex12_23_g22`, `ex12_23_g22_ll`: **StatsPAI problem** — a GARCH(2,2)
  fitted to a simulated GARCH(1,1), close to not identified. Fitted like
  Stata's `arch`, without sign restrictions (`constraints="positive_variance"`),
  `sp.garch` stops at a local maximum: log likelihood −475.169 (β₁ = 1.662,
  β₂ = −0.723). Stata (BFGS, then Newton–Raphson) converges to −467.837
  (β₁ = −0.165, β₂ = 0.853), and `sp.garch`'s own likelihood is the same
  there.
- ❌ `ex12_35_hk_garch`: **Stata's standard errors are off** — the SAS
  AR(1)–GARCH(3,1) of the Hong Kong dollar with the outlier in the mean.
  Both programs reach the same maximum (log likelihood 1044.13033, estimates
  within 1e-4), but the likelihood is flat (ω = 3.5e-5) and Stata's
  numerical second derivatives give standard errors up to 25% larger, which
  change again when Newton–Raphson is run once more from Stata's own
  estimate. A finite-difference Hessian at Stata's estimate gives
  `sp.garch`'s standard errors as the step shrinks.
- ⚠️ `ex12_30_m2`: the GARCH(1,2) of the CREF returns. Same maximum (log
  likelihood −481.8246452); α₁ = −0.00449 is close to zero, so a difference
  of 5e-7 is 1.1e-4 relative.
- ⚠️ `ex11_22_m2`: the boardings model with θ₁ = θ₂ = 0. Same log likelihood
  (158.02343), estimates within 4e-6; the standard error of the MA(3)
  coefficient differs by 1.5e-4 relative (numerical second derivatives).

**Choices made in the port** (decided here, not by the book):

- R's random draws cannot be reproduced in Python, so every simulated series
  is drawn with NumPy (seeds in the scripts) and the same draws go to Stata.
  Those results agree between StatsPAI and Stata but not with the book's
  printed numbers.
- Stata `arima` and `arch` run with Newton–Raphson, tight tolerances and OIM
  standard errors (`$tight` in [`stata/tsa_setup.do`](stata/tsa_setup.do));
  the scripts ask `sp.arima` for `vce="oim"`.
- The hare series has 31 observations, and Stata's `pac` allows at most 12
  lags there, so its ACF and PACF are compared at 12 lags (R shows 14).
- The ADF tests use fixed lag orders (0 and 8) instead of the `ar()` choice
  of the book.
- The TAR model of Chapter 15 searches the threshold with 20% trimming:
  Stata's `threshold` refuses the book's 10% (and 15%) here. The minimum lies
  well inside, and `sp.threshold` finds the same threshold at 10%, 15% and 20%.
- The 48-step CO₂ forecasts (Chapter 10) compare point forecasts only: after
  differencing, Stata's `predict, mse` is the variance of the differenced
  series.
- The CREF GARCH fits have no mean, like tseries' `garch`; tseries starts the
  variance recursion differently and reports outer-product standard errors,
  so the GARCH estimates here differ from the book's. tseries and
  `sp.garch`'s default keep the coefficients non-negative; Stata's `arch`
  does not. The GARCH(1,2), GARCH(2,2) and Hong Kong fits, where a
  coefficient is negative, use `constraints="positive_variance"`, Stata's
  rule.
- Stata has no command for a few of the book's tools, so the do-files compute
  them from Stata's own results: the Bartlett bands of the ACF from
  `corrgram`, `ar()` from `pac, yw`, `BoxCox.ar` from a loop of `arima` fits,
  the TAR with different orders in the two regimes from a loop of `regress`
  fits, and the flat Daniell kernel in the Mata port of `spec.pgram`. The
  theoretical ACFs and spectra come from `estat acplot` and `psdensity`
  after an `arima` held at the book's parameters.
- Conditional sum of squares: R's `CSS` and Stata's `arima, condition` are
  the same estimator for the pure MA models without a mean (Chapter 7); for
  the ARMA(1,1) with a mean they differ, and Stata's version
  (`sp.arima(method="condition")`) is the one compared.

## Not covered

- **Chapters 1, 2 and 4**: plots and simulated paths, no estimates.
- **No StatsPAI function** in StatsPAI 1.48.0: best subset ARMA
  (`armasubsets`), the model-based bootstrap (`arima.boot`),
  transfer-function intervention models and outlier detection (`arimax`,
  `detectAO`, `detectIO`), the threshold likelihood ratio test (`tlrt`), the
  minimum-AIC order selection of `tar()`, and TAR skeletons, simulations and
  forecasts.
- **No Stata counterpart**: the extended ACF (`eacf`, Chapters 6, 11 and
  12). StatsPAI 1.48.0 has `sp.eacf`, but there is nothing in Stata to check
  it against.
- The Monte Carlo studies of Chapters 11 and 13, and every plot.

Each script lists what it leaves out at the top.

## Data

```python
from tsa_data import read
co2 = read("co2")       # monthly CO2 at Alert, Canada, indexed by R's time (1994.0, 1994.083, ...)
```

**Where the data come from.** The book's data sets are those of the authors'
R package TSA. [`tsa_data.py`](tsa_data.py) downloads its 53 `.rda` files
from the GitHub mirror of CRAN, pinned to release 1.3.1, and reads them with
the `rdata` package (no R needed); time series keep their dates (index
`time`, frequency in `df.attrs["frequency"]`). `python tsa_data.py` also
writes CSV copies of the series the do-files use to `~/.cache/tsa-data/csv/`.
`hkrate` (Chapter 12), which
is not in the package, comes from Chan's page. The same data are also posted
there as `.dat` text files (`Datasets.zip`), without their dates.

54 data sets. Those the chapter scripts load:

| Ch. | Data sets |
|---:|---|
| 1 | `color`, `hare`, `larain`, `oilfilters`, `tempdub` |
| 2-3 | `rwalk`, `tempdub` |
| 4 | `ar1.s`, `ar2.s`, `ma1.1.s`, `ma1.2.s`, `ma2.s` |
| 5 | `electricity`, `explode.s`, `ima22.s`, `oil.price` |
| 6-9 | `ar1.s`, `ar1.2.s`, `ar2.s`, `arma11.s`, `color`, `hare`, `larain`, `ma1.1.s`, `ma1.2.s`, `ma2.s`, `oil.price`, `rwalk`, `tempdub` |
| 10 | `co2` |
| 11 | `airmiles`, `bluebird`, `boardings`, `co2`, `electricity`, `milk` |
| 12 | `CREF`, `usd.hkd`, `hkrate` |
| 13 | `star` |
| 14 | `euph`, `flow`, `milk`, `robot`, `star`, `tbone` |
| 15 | `spots`, `veilleux` |

The others (`JJ`, `SP`, `airpass`, `beersales`, `bluebirdlite`, `cref.bond`,
`days`, `deere1`-`deere3`, `eeg`, `gold`, `google`, `hours`, `prescrip`,
`prey.eq`, `retail`, `spots1`, `tuba`, `units`, `wages`, `winnebago`) are
used in the exercises. `python tsa_data.py` prints every data set with its
size.

## Original code

[`original/`](original/): the authors' R scripts that reproduce the book's
figures and analyses, one per chapter (`chap1.R` ... `chap15.R`), from
`scripts.zip` on Chan's page (15 files). The book's functions are in the CRAN
package TSA and are not copied here.

## Gaps

- The authors' site gives no licence for the scripts (the TSA package is
  GPL >= 2).
