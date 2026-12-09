# Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Financial Risk Modelling and Portfolio Optimisation with R" width="180" align="right">

Bernhard Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
(2nd ed., Wiley, 2016). R package: <https://cran.r-project.org/package=FRAPO>.

The book's R listings (shipped by the author in his CRAN package FRAPO) are
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time, wherever both can compute
them: autocorrelations, GEV and GPD fits, t-GARCH, Kendall's tau, betas, descriptive
statistics, unit-root and cointegration tests, VECM and ARIMA forecasts.
Most of the book is distribution fitting, copulas and portfolio
optimisation, which neither StatsPAI nor Stata offers; those listings are
listed below as not covered.

**Parity with Stata: 65 of 72 results identical, 6 within 1e-2, 1 differs
(the rolling ARIMA forecasts: in 5 of 48 windows `sp.arima` stops at a lower
local maximum, in 3 Stata's best point has an MA unit root).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python frapo_data.py                 # downloads the data once, writes CSV copies for Stata
python ch13_tactical_allocation.py   # or open notebooks/ch13_tactical_allocation.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata`, then
`do ch13.do`); they read the CSV copies that `python frapo_data.py` writes to
`~/.cache/frapo-data/csv` (or `$FRAPO_CACHE/csv`). Helpers shared by the
scripts are in [`pffit.py`](pffit.py) (`returnseries`, the Wednesday grid of
Chapter 13, the GARCH result in Stata's terms) and, for Stata, in the
book-local `.ado` files of `stata/`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Financial market data (stylised facts)](ch03_financial_data.py) | [ipynb](notebooks/ch03_financial_data.ipynb) | [do](stata/ch03.do) | 12/12 ✅ |
| 6 | [Suitable distributions for returns](ch06_return_distributions.py) | [ipynb](notebooks/ch06_return_distributions.ipynb) | [do](stata/ch06.do) | 7/7 ✅ |
| 7 | [Extreme value theory](ch07_extreme_values.py) | [ipynb](notebooks/ch07_extreme_values.ipynb) | [do](stata/ch07.do) | 4/4 ✅ |
| 8 | [Modelling volatility](ch08_volatility.py) | [ipynb](notebooks/ch08_volatility.ipynb) | [do](stata/ch08.do) | 4 ✅ · 1 ⚠️ |
| 9 | [Modelling dependence](ch09_dependence.py) | [ipynb](notebooks/ch09_dependence.ipynb) | [do](stata/ch09.do) | 6 ✅ · 2 ⚠️ |
| 10 | [Robust portfolio optimisation](ch10_robust_portfolios.py) | [ipynb](notebooks/ch10_robust_portfolios.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Diversification reconsidered](ch11_diversification.py) | [ipynb](notebooks/ch11_diversification.ipynb) | [do](stata/ch11.do) | 9 ✅ · 3 ⚠️ |
| 13 | [Tactical asset allocation](ch13_tactical_allocation.py) | [ipynb](notebooks/ch13_tactical_allocation.ipynb) | [do](stata/ch13.do) | 17 ✅ · 1 ❌ |

Chapter 2 only installs FRAPO, and Chapters 4 and 5 have no listings.
Chapters 12 and 14 have no result StatsPAI can compute (see below).

What the differences are:

- ❌ `ex13_15_arima` (ARIMA(1,1,1) return forecasts in rolling 260-week
  windows): 40 of 48 forecasts agree. **StatsPAI difference** in five
  windows: `sp.arima` stops at a lower local maximum (by 0.13 to 0.88
  log-likelihood units) than Stata started from a grid of values, which
  finds a maximum near φ ≈ −θ with |φ| between 0.95 and 0.997. R's `arima`
  stops at the same lower points, so the book's numbers do too. In three
  windows Stata's best point has θ = 1, an MA unit root, which `sp.arima`
  and R exclude. The reverse also happens: in the first Nikkei window
  Stata's default start and R stop at 473.82, `sp.arima` at 474.49; the
  do-file therefore tries a 3 × 3 grid of starts in every window.
- ⚠️ `ex8_1_roll_nu`, `ex9_1_garch_cac`, `ex9_1_garch_ftse`: t-GARCH fits
  with the same log likelihood on both sides (to 1e-8), where the
  likelihood is flat; ν or the GARCH terms differ by at most 3e-4.
- ⚠️ `ex11_3_tau`, `ex11_3_lambda`, `ex11_3_wtd`: **Stata difference** —
  for two of the 457 stocks Stata's `ktau` counts returns that differ by
  1e-14 as ties in the score but not in the tau-b denominator; StatsPAI
  agrees with R and scipy. The tail-dependence weights follow from tau.

Choices and departures from the book's code (each explained in the
script):

- **Sampling of the back tests.** Chapter 8 refits the t-GARCH on every
  250th of the 3002 windows (13 fits); Chapter 13 recomputes all 27 VECM
  windows, the FX GARCH forecasts of the first entropy-pooling window, and
  every 50th of the 393 ARIMA windows (8 windows × 6 indices).
- **GARCH.** fGarch starts the variance recursion at the sample variance;
  `sp.garch` follows Stata's `arch` (`presample="stata"`) and is compared
  with it, so the estimates differ from fGarch's in the third or fourth
  digit. Standard errors from the observed information (`vce="oim"`).
- **`C11R5` portfolio returns.** The book's `rowSums(RALB * WBeta / 100)`
  recycles the weight vector down the columns instead of applying it stock
  by stock; the port uses the intended `RALB @ WBeta / 100`, so the standard
  deviation and Gaussian ES of `ex11_5_risk` differ from the book's output.
- **VECM bands.** `vars::vec2var` divides the residual cross-products by T
  (as `sp.vec(...).forecast()` does by default); Stata's `fcast compute`
  divides by T − d. The comparison uses `sigma_df="unbiased"`; with the
  default the bands are the book's.
- **ADF lags.** `ur.df(..., selectlags = "AIC")` with its default
  `lags = 1` has only one candidate, so every ADF regression of `C13R1`
  uses one lagged difference (`dfuller, lags(1)`).
- **Return-view rule of `C13R2`.** The book's `RE` takes the lower band
  for positive and negative views alike; the port does the same.

Not covered (no StatsPAI counterpart, listed in the notes on StatsPAI):

- Ch. 6: generalised hyperbolic, hyperbolic and NIG fits, their VaR/ES and
  shape triangle (`ghyp`); the generalised lambda distribution and its VaR
  (`lmomco`, `fBasics::gldFit`). Only the normal reference is ported.
- Ch. 7: the r-largest order statistics model (`rlarg.fit`), the
  declustered point process, the probability-weighted-moments GEV fit, the
  profile likelihoods and the 95% GPD risk measures (below the threshold,
  which `sp.gpd_fit` refuses). The GEV and GPD maximum-likelihood fits
  (`sp.gev_fit`, `sp.gpd_fit`, new in StatsPAI 1.48.0) are compared with
  Stata's `mlexp`.
- Ch. 9: the t copula fitted by Kendall's tau, its simulation and the
  portfolio ES; the Clayton–Gumbel mixture copula by ML.
- Ch. 10: the robust covariance estimators (MCD, MVE, OGK, M, MM, S,
  Stahel–Donoho) and the minimum-variance and SOCP portfolios built on them.
- Ch. 11: the GMV, most-diversified, minimum-tail-dependence and ERC
  portfolios and their risk measures (`C11R1`–`C11R2`); the CVaR-budget
  portfolios by differential evolution (`C11R6`).
- Ch. 12: every risk-optimal portfolio (minimum CVaR, drawdown-constrained;
  `fPortfolio`, `Rglpk`) — all numbers depend on LP/QP solutions.
- Ch. 13: Black–Litterman (`BLCOP`), copula opinion pooling with a
  multivariate skewed-t market, entropy pooling, the GPD-based ES and the
  linear-programming allocation.
- Ch. 14: probabilistic utility by MCMC (hand-written Metropolis–Hastings,
  `adaptMCMC`, `MCMCpack`, Stan).
- Plots throughout.

## Data

```bash
pip install -r ../../requirements.txt
python frapo_data.py      # downloads the data once into ~/.cache/frapo-data, CSV copies in csv/
```

```python
from frapo_data import read
prices = read("StockIndex")     # month-end prices of six stock indices, indexed by date
```

**Where the data come from.** Most data sets ship in the author's CRAN package FRAPO. The book's
listings also call `data()` on data sets of other CRAN packages and of base R; those are fetched
too. Every file comes from the GitHub mirror of CRAN (`github.com/cran/<package>`) at a fixed
release tag, or from R's own sources at a fixed commit, so the downloads do not change.
[`frapo_data.py`](frapo_data.py) reads the R files with `rdata` (R is not needed) and keeps their
dates as a `DatetimeIndex` named `date`.

24 data sets, 2.3 MB:

| Data set | Source | Used in | Rows × cols | Content |
|---|---|---|---|---|
| `ESCBFX` | FRAPO 0.4-2 | Ch. 13 | 3427 × 7 | daily EUR spot rates of major currencies |
| `EuroStoxx50` | FRAPO | Ch. 12 | 265 × 48 | weekly prices, EURO STOXX 50 constituents |
| `FTSE100` | FRAPO | – | 265 × 79 | weekly prices, FTSE 100 constituents |
| `INDTRACK1`–`INDTRACK6` | FRAPO | Ch. 6 (3), Ch. 11 (6) | 291 × 32 … 458 | weekly index and constituent prices (Beasley's OR-Library index-tracking sets: Hang Seng, DAX 100, FTSE 100, S&P 100, Nikkei 225, S&P 500); no dates |
| `MIBTEL` | FRAPO | – | 265 × 226 | weekly prices, MIBTEL constituents |
| `MultiAsset` | FRAPO | Ch. 11, 12, 14 | 85 × 10 | month-end prices of stock and bond indices and gold |
| `NASDAQ` | FRAPO | – | 265 × 2196 | weekly prices, NASDAQ constituents |
| `SP500` | FRAPO | Ch. 6 | 265 × 476 | weekly prices, S&P 500 constituents |
| `StockIndex` | FRAPO | Ch. 10, 12 | 240 × 6 | month-end prices of six stock indices |
| `StockIndexAdj` | FRAPO | – | 240 × 6 | the same, adjusted |
| `StockIndexAdjD` | FRAPO | Ch. 13 | 5202 × 6 | adjusted daily prices of six stock indices |
| `DJ.df` | QRM 0.4-35 | Ch. 9 | 2527 × 31 | daily Dow Jones 30 prices with a `DATE` column |
| `DowJones30` | fBasics 4052.98 | Ch. 6, 7 | 2529 × 30 | daily Dow Jones 30 prices |
| `nyse` | fBasics 4052.98 | Ch. 7 | 9311 × 1 | daily NYSE composite index |
| `SPISECTOR` | fPortfolio 4023.84 | Ch. 11 | 2216 × 10 | daily Swiss SPI sector indices |
| `NYSESW` | AER 1.2-17 | Ch. 8 | 4003 × 1 | daily NYSE composite index, 1990–2005 |
| `bmw`, `siemens` | evir 1.7-4 | Ch. 3, 7 | 6146 × 1 | daily log returns of BMW and Siemens shares |
| `EuStockMarkets` | R `datasets` | Ch. 3, 9, 13 | 1860 × 4 | daily DAX, SMI, CAC, FTSE closes; an R `ts`, index = time in years |

"Used in" is taken from the `data()` calls of the listings in `original/`.

## Original code

[`original/`](original/): the book's 70 R listings and one Stan model, `inst/BookEx/C<chapter>R<listing>.R`
for Chapters 2–14, as Pfaff ships them in FRAPO 0.4-2 (GPL ≥ 3), plus `man/BookEx.Rd`, which
describes them, and the package's `DESCRIPTION`.

## Gaps

- `DJ.df$DATE` is a POSIX time saved without a time zone: read in UTC it shows 23:00 of the day
  before (midnight Central European Time, where the file was written). `DATE.dt.round("D")` gives
  the trading day.
- Some listings build their data from earlier listings (the Black–Litterman views `qv`, `WBlL1`,
  `WPriorL1` in Chapter 13); they are not separate data sets.
