# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Analysis of Integrated and Cointegrated Time Series with R" width="180" align="right">

Bernhard Pfaff, *Analysis of Integrated and Cointegrated Time Series with R*
(2nd ed., Springer, 2008).
[Publisher's page](https://link.springer.com/book/10.1007/978-0-387-75967-8)
· R packages [urca](https://cran.r-project.org/package=urca) and
[vars](https://cran.r-project.org/package=vars).
The book's 51 R listings, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 109 of 116 results identical, 6 within 1e-2, 1
differs (all explained; the 6 ⚠️ are one VECM's standard errors, scaled by
a different small-sample divisor, and the ❌ is one cell of an ARMA AIC
grid where `sp.arima` keeps the MA part invertible).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-pfaff-cointegrated-time-series-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-pfaff-cointegrated-time-series-done.md).

## Run it

```bash
pip install -r ../../requirements.txt
python urca_data.py                  # downloads the data once, writes CSV copies for Stata
python ch08_multiple_equation.py     # or open notebooks/ch08_multiple_equation.ipynb
```

Chapters 1–4 simulate their data with NumPy; each script writes its draws
to `~/.cache/urca-data/sim/` (or `$URCA_CACHE/sim/`), where the do-files
read them. So run `python urca_data.py` and the chapter script before
`stata/chNN.do`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Univariate analysis of stationary time series](ch01_univariate_stationary.py) | [ipynb](notebooks/ch01_univariate_stationary.ipynb) | [do](stata/ch01.do) | 13 ✅ · 1 ❌ |
| 2 | [Multivariate analysis of stationary time series (VAR, SVAR)](ch02_var_svar.py) | [ipynb](notebooks/ch02_var_svar.ipynb) | [do](stata/ch02.do) | 20/20 ✅ |
| 3 | [Non-stationary time series, long memory](ch03_nonstationary.py) | [ipynb](notebooks/ch03_nonstationary.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [Cointegration](ch04_cointegration.py) | [ipynb](notebooks/ch04_cointegration.ipynb) | [do](stata/ch04.do) | 14/14 ✅ |
| 5 | [Testing for the order of integration](ch05_unit_roots.py) | [ipynb](notebooks/ch05_unit_roots.ipynb) | [do](stata/ch05.do) | 13/13 ✅ |
| 6 | [Further considerations: structural breaks, seasonal unit roots](ch06_breaks_seasonal.py) | [ipynb](notebooks/ch06_breaks_seasonal.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Single-equation methods (Engle–Granger)](ch07_single_equation.py) | [ipynb](notebooks/ch07_single_equation.ipynb) | [do](stata/ch07.do) | 9/9 ✅ |
| 8 | [Multiple-equation methods (Johansen, VECM)](ch08_multiple_equation.py) | [ipynb](notebooks/ch08_multiple_equation.ipynb) | [do](stata/ch08.do) | 33 ✅ · 6 ⚠️ |

**Simulated data.** Listings 1-1, 1-2 and the whole of Chapters 2–4
draw with R's random numbers, which NumPy cannot reproduce. Here NumPy draws
from the book's data-generating processes (the book's seeds, NumPy's
generator) are written to CSV and read by the do-files: StatsPAI and Stata
see the same series, so the comparison is exact, but the numbers are not
the book's.

What the differences are:

- ⚠️ `ex8_2_beta`, `ex8_2_p1`, `ex8_2_p2`, `ex8_2_e12`, `ex8_2_i1`,
  `ex8_2_i2` (UK PPP/UIP VECM, rank 2): **StatsPAI difference** — estimates
  and log likelihood match; `sp.vec` divides the residual covariance by
  T − 8, Stata's `vec` by T − floor(46/5) = T − 9, so every standard error
  is √(52/51) = 1.0098 times StatsPAI's. In the other VECMs (Canada,
  Chapter 4) the two divisors happen to coincide.
- ❌ `ex1_3_aic_p3q2` (AIC of ARMA(3,2) for US unemployment): **StatsPAI
  difference** — Stata's maximum has an MA root on the unit circle (log
  likelihood −44.03); `sp.arima` keeps the MA polynomial invertible and
  stops at −47.16 without a warning. The model chosen by AIC, ARMA(2,3),
  is the same.

Decisions taken in porting (also stated in each script):

- **The book's UK and Danish models without their dummies.** `ca.jo` is
  run there with centred seasonal dummies and oil-price dummies;
  StatsPAI's Johansen functions take no exogenous terms, so Chapter 8 fits
  the same models without them on both sides (the book's numbers differ).
- **Restricted cointegrating vectors.** Stata's `vec, bconstraints()`
  (switching algorithm) does not converge for two of the book's
  hypotheses (H3.2, H5.2) even after 20 000 iterations; the do-file checks
  `sp.johansen_lrtest` against Johansen's closed-form eigenvalue solution
  in Mata ([`stata/jolr.mata`](stata/jolr.mata)) instead.
- **The SVAR A-model** has several likelihood maxima; Stata's default
  start stops at a poor one, so the do-file starts `svar` from a grid and
  keeps the best fit (the one StatsPAI finds).
- **VAR trend.** `vars` and StatsPAI count the linear trend from 1 at the
  first estimation observation; the do-file builds Stata's `exog(t)` the
  same way.
- **VECM forecasts and impulse responses** use `sigma_df="unbiased"`,
  Stata's divisor T − d after `vec`; StatsPAI's default is the ML divisor.
- **Listing 3-4** is ported as the book writes it (frequency in cycles in
  `sin(f/2)`, `π/6` in the standard error); Stata's `pergram` neither
  detrends nor tapers, so the do-file builds R's `spec.pgram` periodogram
  in Mata.
- **auto.arima** (stepwise, AIC) is replaced by the full 16-model AIC grid;
  `sp.arima(auto=True)` picks by AICc and has no `ic=` option.

Not covered (no StatsPAI counterpart; listed in the notes on StatsPAI):
the ERS point-optimal test and the Schmidt–Phillips tests (Chapter 5);
the HEGY seasonal unit-root tests (Chapter 6); the Phillips–Ouliaris tests
(Chapter 7); seasonal and exogenous dummies in Johansen's procedure,
`bh6lrtest`, the Lütkepohl–Saikkonen–Trenkler test and the structural VECM
with its impulse responses and FEVD (Chapter 8); the multivariate
portmanteau and ARCH-LM tests, the fluctuation test and the instantaneous
causality test of VARs (Chapters 2, 4, 8); the multivariate normality
test of a VECM in VAR form (Chapter 4); the rescaled-range and GPH
estimators as functions (Chapter 3 computes them by hand). Also left out:
all figures (series, correlograms, spectra, fan charts, stability and
impulse-response plots) and R bookkeeping (`args`, `class`, `methods`,
`slotNames`).

## Data

```bash
pip install -r ../../requirements.txt
python urca_data.py      # downloads the data once into ~/.cache/urca-data (or $URCA_CACHE)
```

```python
from urca_data import read
nporg = read("nporg")        # Nelson-Plosser macroeconomic series, annual
canada = read("Canada")      # quarterly, indexed by R's time (1980.0, 1980.25, ...)
```

**Where the data come from.** The book's data sets are those of the
author's R packages: 15 from urca and `Canada` from vars.
[`urca_data.py`](urca_data.py) downloads their `.rda` files from the GitHub
mirror of CRAN, pinned to the releases urca 1.3-4 and vars 1.6-1, and reads
them with the `rdata` package (no R needed). Time series keep their dates
(index `time`, frequency in `df.attrs["frequency"]`); the `Raotbl*` tables
keep R's row names (`"1953.1"` = 1953 Q1).

| Data set | Listings that load it | Rows × cols |
|---|---|---|
| `npext` | 1-3 | 129 × 15 |
| `Raotbl3` | 5-1, 5-2, 7-1, 7-3 | 99 × 6 |
| `nporg` | 5-3, 5-4, 5-5, 6-2 | 111 × 15 |
| `UKconinc` | 6-3 | 120 × 2 |
| `UKpppuip` | 8-1 | 62 × 7 |
| `denmark` | 8-7 | 55 × 6 |
| `Canada` (vars) | 8-8 | 84 × 4 |
| `Raotbl1`, `Raotbl2`, `Raotbl4`-`Raotbl7`, `UKconsumption`, `ecb`, `finland` | none (shipped with urca) | — |

The other listings simulate their data.

`python urca_data.py` prints every data set with its size and writes CSV
copies of the seven data sets the do-files use to `~/.cache/urca-data/csv/`.

## Original code

[`original/`](original/): the R code of the book's 51 listings
(`inst/book-ex/Rcode-<chapter>-<listing>.R`: Chapter 1: 4, 2: 11, 3: 4, 4: 4,
5: 5, 6: 3, 7: 3, 8: 17), which the author ships inside urca (release 1.3-4,
GPL >= 2), with urca's licence files.

## Gaps

- The listings also call the R packages `dse1`, `fracdiff`, `forecast`,
  `lmtest`, `tseries` and `uroot`; their data all come from urca and vars.
- The do-files need the SSC packages `kpss` and `zandrews`
  (`ssc install kpss`, `ssc install zandrews`).
