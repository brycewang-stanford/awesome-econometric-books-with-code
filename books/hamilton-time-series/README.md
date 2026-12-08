# Hamilton, *Time Series Analysis* — in StatsPAI

<img src="cover.jpg" alt="Cover of Time Series Analysis" width="180" align="right">

James D. Hamilton, *Time Series Analysis* (Princeton University Press, 1994).
[Author's software page](https://econweb.ucsd.edu/~jhamilto/software.htm#book)

The book's examples that RcompHam94, its R companion, reproduces are re-run
with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 88 of 93 results identical, 3 within 1e-2, 2 differ
(both the same StatsPAI GARCH problem: `sp.garch` keeps α₁ + α₂ ≤ 1, and
the ARCH(2) maximum lies beyond it).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-hamilton-time-series-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-hamilton-time-series-done.md).

## Run it

```bash
pip install statspai jupytext
python ham_data.py              # downloads the data once, writes CSV copies for Stata
python ch17_unit_roots.py       # or open notebooks/ch17_unit_roots.ipynb
```

The Stata reference runs are in [`stata/`](stata/): `python ham_data.py`
first (it writes the CSVs to `~/.cache/ham-data/csv`), and `python
ch14_gmm.py` before `stata/ch14.do` (it writes the simulated draws).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [Forecasting: sample ACF and PACF of GNP growth](ch04_forecasting.py) (p. 112) | [ipynb](notebooks/ch04_forecasting.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 6 | [Spectral analysis of industrial production](ch06_spectral.py) (p. 167) | [ipynb](notebooks/ch06_spectral.ipynb) | [do](stata/ch06.do) | 4/4 ✅ |
| 13 | [The Kalman filter: a common-factor model of consumption and income](ch13_kalman.py) (pp. 376, 382) | [ipynb](notebooks/ch13_kalman.ipynb) | [do](stata/ch13.do) | 6/6 ✅ |
| 14 | [Generalized method of moments](ch14_gmm.py) (p. 410) | [ipynb](notebooks/ch14_gmm.ipynb) | [do](stata/ch14.do) | 4 ✅ · 1 ⚠️ |
| 17 | [Unit roots: Dickey–Fuller and Phillips–Perron tests](ch17_unit_roots.py) (p. 489) | [ipynb](notebooks/ch17_unit_roots.ipynb) | [do](stata/ch17.do) | 22/22 ✅ |
| 19 | [Cointegration: PPP, consumption and income, dynamic OLS](ch19_cointegration.py) (p. 582) | [ipynb](notebooks/ch19_cointegration.ipynb) | [do](stata/ch19.do) | 31/31 ✅ |
| 20 | [Johansen's test and restrictions on the cointegrating vector](ch20_johansen.py) (p. 647) | [ipynb](notebooks/ch20_johansen.ipynb) | [do](stata/ch20.do) | 8/8 ✅ |
| 21 | [ARCH: the federal funds rate](ch21_arch.py) (p. 660) | [ipynb](notebooks/ch21_arch.ipynb) | [do](stata/ch21.do) | 6 ✅ · 2 ⚠️ · 2 ❌ |
| 22 | [Markov switching in GNP growth](ch22_markov_switching.py) (p. 697) | [ipynb](notebooks/ch22_markov_switching.ipynb) | [do](stata/ch22.do) | 5/5 ✅ |

What the differences are:

- ❌ `ex21_660_arch2`, `ex21_660_arch2_robust`, ⚠️ `ex21_660_arch2_ll`:
  **StatsPAI difference** — the maximum of the AR(1)–ARCH(2) likelihood
  has α₁ + α₂ = 1.49 (Stata, log likelihood −206.512); `sp.garch` keeps
  α₁ + α₂ ≤ 1 and stops on that boundary (−207.353).
- ⚠️ `ex21_660_arch2_boundary`: **StatsPAI difference** — against Stata's
  fit with α₁ + α₂ = 1 imposed, StatsPAI 1.47.0 stops just short of the
  constrained maximum (log likelihood −207.352959 vs −207.352935). StatsPAI
  main reaches it and warns.
- ⚠️ `ex14_410_ml`: the same estimate; Stata's `mlexp, vce(robust)`
  multiplies the sandwich by n/(n − 1), `sp.gmm` does not (1e-3 relative in
  the standard error).

Also worth knowing: in Chapter 13 the factor model is fitted to the growth
rates in percent, because on their own scale (variances of order 1e-5)
`sp.statespace` reaches the maximum but returns NaN standard errors; the
estimates are converted back exactly. `sp.johansen`, `sp.vec` and
`sp.johansen_lrtest` count lagged differences, so Stata's `lags(12)` is
`lags=11`.

Not covered:

- p. 50 (theoretical autocorrelations of ARMA processes)
  and pp. 4, 5, 15 (dynamic multipliers of difference equations): StatsPAI
  1.47.0 has no ARMA autocorrelation or ψ-weight function (`sp.arma_acf`
  and `sp.arma_to_ma` are on StatsPAI main, not yet released), and Stata
  has no command for them.
- p. 55 (simulated AR(1) paths): a plot of R's `rnorm` draws,
  with no estimation.
- p. 448 (GPH estimates of the fractional difference d, `fdGPH`): StatsPAI
  has no long-memory estimator, Stata no built-in GPH.
- The Bartlett-window spectra of Figures 6.5–6.6: `sp.periodogram` has no
  lag-window estimator; they are computed in NumPy in `ch06_spectral.py`
  and not checked.
- The regression form of the ARCH mean in `p660.R` (y on a constant and
  y_{t−1}): `sp.garch` takes no regressors, so the AR(1)-disturbance form
  (Stata `arch y, ar(1)`) is compared instead.
- p. 51 and all other plots.

## Data

```python
from ham_data import read
gnp = read("gnpdata")   # U.S. GNP, quarterly, indexed by R's time (1951.0, 1951.25, ...)
```

**Where the data come from.** Hamilton publishes no data files for the
book's examples. His page links RcompHam94 (2010), an R companion by Robert
Bell and Matthieu Stigler that reproduces part of the book and ships the data
it needs. [`ham_data.py`](ham_data.py) downloads that zip file once, unpacks
its seven `.rda` files and reads them with the `rdata` package (no R needed).
Hamilton's server sends an incomplete certificate chain that Python rejects,
so the module downloads the Wayback Machine's copy of 12 August 2020, which
is byte-identical to the live file (same MD5 on 7 December 2026).

| Data set | Contents | Demo scripts (book page) | Rows × cols |
|---|---|---|---|
| `coninc` | U.S. consumption and disposable income | p. 376, p. 582 | 171 × 2 |
| `fedfunds` | federal funds rate | p. 660 | 563 × 1 |
| `gnp1996` | GDP and GNP | p. 112 | 217 × 3 |
| `gnpdata` | GNP and recession dates | p. 697 | 136 × 2 |
| `gnptbill` | Treasury bill rate and GNP | p. 448, p. 489 | 169 × 2 |
| `indprod` | industrial production | p. 167 | 515 × 2 |
| `ppp` | Italian and U.S. prices, lira-dollar rate | p. 582, p. 647 | 502 × 3 |

The `zooreg` series are indexed by R's time (index `time`, frequency in
`df.attrs["frequency"]`); `gnp1996` and `indprod` are data frames with a date
column.

## Original code

[`original/`](original/): RcompHam94's demo scripts, `demo/pN.R` for the
example on page N of the book (16 scripts: pp. 4, 5, 15, 50, 51, 55, 112, 167,
376, 410, 448, 489, 582, 647, 660, 697), the Sweave sources that explain them
(`doc/pN.H`, `doc/Companion.Rnw`) and the package's `DESCRIPTION` (GPL >= 2),
37 files.

## Gaps

- Hamilton's own example code is in RATS, on Estima's site
  (<https://estima.com/cgi-bin/bookbrowser_singlebook.cgi?Textbook=hamilton>),
  which serves it through a dynamic page; it is not copied here.
- RcompHam94 covers only part of the book (its authors call it incomplete);
  the data of the other examples are not published.
