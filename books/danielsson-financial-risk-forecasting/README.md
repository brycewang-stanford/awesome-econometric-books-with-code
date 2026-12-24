# Daníelsson, *Financial Risk Forecasting* — in StatsPAI

<img src="cover.jpg" alt="Cover of Financial Risk Forecasting" width="180" align="right">

Jón Daníelsson, *Financial Risk Forecasting: The Theory and Practice of Forecasting Market Risk,
with Implementation in R and Matlab* (Wiley, 2011). <https://www.financialriskforecasting.com/>

The R listings of the book, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and Python and
checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): all 55 results identical.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

Most numbers in this book are VaR and ES forecasts and their backtests.
StatsPAI 1.48.0 computes them: `sp.value_at_risk` (historical, normal,
portfolio), `sp.fit_distribution` (the Student-t fit), `sp.rolling_var`
(moving-window, EWMA and historical forecasts), `sp.var_backtest`
(violation ratio, Kupiec and Christoffersen tests, normalised ES) and
`sp.hill`. Stata has no such commands, so the do-files do the book's
arithmetic in Stata/Mata. StatsPAI also does the descriptive statistics,
the Jarque–Bera, autocorrelation and Ljung–Box tests, correlations and
every GARCH fit (`sp.garch`). The option prices and the simulations of
Chapters 6 and 7 and the EWMA correlations of Chapter 3 are NumPy.

## Run it

```bash
pip install statspai jupytext
python frf_data.py              # downloads the data once; writes the CSV and draw files for Stata
python ch05_implementing_risk_forecasts.py   # or open notebooks/ch05_implementing_risk_forecasts.ipynb
```

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Financial markets, prices and risk](ch01_financial_markets.py) | [ipynb](notebooks/ch01_financial_markets.ipynb) | [do](stata/ch01.do) | 7/7 ✅ |
| 2 | [Univariate volatility modelling](ch02_univariate_volatility.py) | [ipynb](notebooks/ch02_univariate_volatility.ipynb) | [do](stata/ch02.do) | 8/8 ✅ |
| 3 | [Multivariate volatility models](ch03_multivariate_volatility.py) | [ipynb](notebooks/ch03_multivariate_volatility.ipynb) | [do](stata/ch03.do) | 2/2 ✅ |
| 4 | [Risk measures](ch04_risk_measures.py) | [ipynb](notebooks/ch04_risk_measures.ipynb) | [do](stata/ch04.do) | 1/1 ✅ |
| 5 | [Implementing risk forecasts](ch05_implementing_risk_forecasts.py) | [ipynb](notebooks/ch05_implementing_risk_forecasts.ipynb) | [do](stata/ch05.do) | 14/14 ✅ |
| 6 | [Analytical VaR for options and bonds](ch06_analytical_var_options.py) | [ipynb](notebooks/ch06_analytical_var_options.ipynb) | [do](stata/ch06.do) | 1/1 ✅ |
| 7 | [Simulation methods for VaR](ch07_simulation_var.py) | [ipynb](notebooks/ch07_simulation_var.ipynb) | [do](stata/ch07.do) | 10/10 ✅ |
| 8 | [Backtesting and stress testing](ch08_backtesting.py) | [ipynb](notebooks/ch08_backtesting.ipynb) | [do](stata/ch08.do) | 11/11 ✅ |
| 9 | [Extreme value theory](ch09_extreme_value.py) | [ipynb](notebooks/ch09_extreme_value.ipynb) | [do](stata/ch09.do) | 1/1 ✅ |

How these numbers relate to the book's:

- **GARCH.** rugarch starts the variance recursion differently from Stata's
  `arch`, whose convention `sp.garch` follows (`presample="stata"`), so the
  book's printed GARCH estimates and GARCH VaRs differ from these in the
  third or fourth digit. The GARCH models of Chapters 5 and 8 are fitted to
  the returns in percent on both sides (Stata's `arch` does not converge well
  on returns with a variance of about 1e-4); the VaR is converted back.
- **APARCH with δ = 2** (Listing 2.3) is GJR-GARCH reparametrised; the GJR
  fit is compared and the APARCH α and γ are derived from it on both sides.
- **APARCH with δ estimated** (Listing 2.3, `res4`) is fitted with
  `sp.garch(model="aparch")` but not compared: Stata's `arch, aparch`
  reports a log likelihood (−6969.857) that is not the sum of the normal
  log densities at its own predicted variances (−6970.0118), so it is no
  reference. StatsPAI's maximum is −6970.0116.
- **Student-t VaR** (Listing 5.13): `sp.fit_distribution(dist="t")` and
  Stata's `mlexp` maximise the same location-scale t likelihood.
- **Simulations (Chapter 7).** R's random numbers cannot be reproduced in
  Python. The draws are made once with NumPy (`frf_data.draws`, fixed seeds)
  and Stata reads the same numbers, so both sides compute the same
  simulation; the book's printed numbers differ by simulation noise.
- **Backtest (Chapter 8).** The rolling GARCH(1,1) is refitted on every 50th
  of the 4676 windows only (94 VaR forecasts, compared one by one):
  `sp.garch` takes about 0.25 s per fit, some 20 minutes for the full loop. The
  GARCH violation ratio and coverage tests, which need every forecast, are
  therefore not computed; EWMA, MA and HS use all 4676 days. Stata fits each
  window on its own (`keep in t1/t2`), as the book does: `arch ... in t1/t2`
  on the full data starts the variance recursion differently.
- **The GARCH constraint (Chapter 8).** In 13 of the 94 windows (days
  3201–3951) Stata's maximum has α + β between 1.0002 and 1.0045. By
  default `sp.garch` keeps α + β < 1, as rugarch (the book's package)
  does, and would stop on that boundary; the backtest uses
  `constraints="positive_variance"`, which drops the stationarity
  constraint as Stata's `arch` does, and all 94 windows match. (Stata's
  Newton–Raphson from its default start stops at a lower local maximum in
  one window; the do-file also fits with BHHH first and keeps the higher
  likelihood.)
- Listing 8.15 continues the EWMA variance from where the backtest loop of
  Listing 8.5 stopped, as the book's code does.

Not covered: GO-GARCH and DCC (Listings 3.5 and 3.7), because StatsPAI
1.48.0 has no multivariate GARCH; APARCH with δ estimated is shown but not
compared (see above). Also left out: the appendix (an introduction to R),
plots, printing random numbers (Listing 7.3) and timing code.

## Data

```bash
pip install -r ../../requirements.txt
python frf_data.py      # downloads the data once into ~/.cache/frf-data
```

```python
from frf_data import read
price = read("index")                 # as read.csv('index.csv') in the listings
```

**Where the data come from.** Every listing reads one of two CSV files that the author publishes
next to the code (<https://www.financialriskforecasting.com/book-code/>).
[`frf_data.py`](frf_data.py) downloads them into `~/.cache/frf-data`. The site has no versioned
copies: the module takes the current files (last changed in May 2023, when the code was updated).

2 data sets, 0.4 MB:

| Data set | File | Rows × cols | Content | Used in |
|---|---|---|---|---|
| `index` | `index.csv` | 5677 × 1 | prices of a simulated stock index (`Index`) | Ch. 1, 2, 8 |
| `stocks` | `stocks.csv` | 5677 × 3 | prices of three simulated stocks (`A`, `B`, `C`) | Ch. 1, 3, 5 |

The listings work with log returns, `y = diff(log(price$Index))`. Chapters 4, 6, 7 and 9 use
simulated data or returns built in earlier listings.

For the Stata reference runs in [`stata/`](stata/), `python frf_data.py` also writes CSV copies of
the prices to `<cache>/csv/` and the random draws of Chapter 7 (NumPy, fixed seeds) to
`<cache>/sim/` as Stata files (about 250 MB).

## Original code

[`original/`](original/), 40 files: the book's code listings for Chapters 1–9 and the appendix
(the introduction of Appendices B/C), one file per chapter and language: `chNN.R` and `chNN.m`
(R and MATLAB, as in the book) and `chNN.py` and `chNN.jl` (Python and Julia, added by the author's
team; all four last checked in June 2022). A `---- Listing n.m` comment comes before each listing.
The site shows the code as web pages of listing pairs; the files are taken from the R/MATLAB and
Python/Julia pages.

## Gaps

- No licence is stated for the code or the data.
- Some listings have no port: the site's Python cells for Listings 3.5–3.10 (OGARCH, DCC,
  correlation comparison) are empty, and so are the Julia cells for 3.5, 3.9 and 5.13. The R and
  MATLAB listings are complete. The R code uses `rugarch` and `rmgarch` for the GARCH models.
