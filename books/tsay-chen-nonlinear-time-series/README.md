# Tsay and Chen, *Nonlinear Time Series Analysis* — in StatsPAI

<img src="cover.jpg" alt="Cover of Nonlinear Time Series Analysis" width="180" align="right">

Ruey S. Tsay and Rong Chen, *Nonlinear Time Series Analysis* (Wiley, 2018).
[Authors' book page](https://faculty.chicagobooth.edu/ruey-s-tsay/research/nonlinear-time-series-analysis)
· R package [NTS](https://cran.r-project.org/package=NTS). The authors' R
commands, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 48 of 49 results identical, 1 differs (the EGARCH
standard errors of the mean and the variance constant).** Full
report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python nts_data.py             # downloads the book's data once, writes CSV copies for Stata
python ch02_parametric.py      # or open notebooks/ch02_parametric.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`do ch02.do` from that
folder, after `python nts_data.py`); their results are in
[`parity/stata_results/`](parity/stata_results/), and
`python ../../tools/compare.py books/tsay-chen-nonlinear-time-series` (from the
repository root, without `../../`) rewrites the parity report. The helpers
that put StatsPAI's results in the shape of the Stata export are in
[`ntsfit.py`](ntsfit.py); the book-local Stata helpers (`parima`, `parch`,
`pms`) are next to the do-files.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Why should we care about nonlinearity?](ch01_nonlinearity.py) | [ipynb](notebooks/ch01_nonlinearity.ipynb) | [do](stata/ch01.do) | 3/3 ✅ |
| 2 | [Univariate parametric nonlinear models](ch02_parametric.py) | [ipynb](notebooks/ch02_parametric.ipynb) | [do](stata/ch02.do) | 20/20 ✅ |
| 3 | [Univariate nonparametric models](ch03_nonparametric.py) | [ipynb](notebooks/ch03_nonparametric.ipynb) | [do](stata/ch03.do) | 9/9 ✅ |
| 4 | [Neural networks, deep learning and tree-based methods](ch04_ml_trees.py) | [ipynb](notebooks/ch04_ml_trees.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | [Analysis of non-Gaussian time series](ch05_nongaussian.py) | [ipynb](notebooks/ch05_nongaussian.ipynb) | [do](stata/ch05.do) | 5 ✅ · 1 ❌ |
| 6 | [State space models](ch06_state_space.py) | [ipynb](notebooks/ch06_state_space.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Nonlinear state space models (hidden Markov models)](ch07_nonlinear_ss.py) | [ipynb](notebooks/ch07_nonlinear_ss.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |

Chapter 8 (sequential Monte Carlo) is not covered: its examples are
simulations driven by R's random numbers, and Stata has no particle filter.

What the differences are:

- ❌ `ex5_4_egarch`: the standard errors of the mean (.0155 against
  .0190) and of the variance constant (.0035 against .0040) of the
  EGARCH(1,1) are smaller in StatsPAI. The likelihood has kinks in the mean
  (the |z| term). Stata's numerical Hessian steps across them and depends
  on the step; StatsPAI holds the sign of each shock fixed
  (`hessian="numeric"` changes nothing in the first five digits).
  The estimates differ by up to 1.8e-3 because Stata stops early: StatsPAI's
  log likelihood (−3599.9331788) is higher than Stata's (−3599.9331795), and
  Stata's own likelihood gives StatsPAI's value at StatsPAI's estimates.

How the comparisons are set up (details in each chapter's opening cell):

- **Keenan and Tsay tests**: `sp.keenan_test(constant=False)` and
  `sp.tsay_test` are TSA's tests; Stata has no command for them, so the Stata
  side builds them from OLS as TSA does (Keenan's AR has no constant and its
  F is rescaled). On the posted
  `m-precipitationLondon.txt` Keenan's statistic is the book's (29.23); the
  book's unemployment-rate statistics come from a slightly different copy of
  the series.
- **ARIMA** fits use exact maximum likelihood with OIM standard errors on
  both sides (`vce="oim"`; `sp.arima` and Stata's `arima` both default to OPG).
- **Threshold models** are compared at the threshold found by `sp.threshold`
  and Stata's `threshold` (the same on both sides); TSA's `tar` picks each
  regime's order by AIC and searches its own grid.
- **Markov switching and hidden Markov models**: states are ranked by their
  standard deviation on both sides. The 3-state model of US GDP has two
  transition probabilities on the boundary; Stata runs from StatsPAI's
  estimates with those two held fixed, and reports no standard errors for the
  transition probabilities. For the S&P 500 returns StatsPAI and Stata reach a
  2-state maximum (log likelihood 949.645) higher than the book's (949.064);
  the 3-state model is shown but not compared, as Stata's `mswitch` does not
  converge on it.
- **Local level model**: the exact diffuse likelihood (`init="exact"`,
  Stata `method(dejong)`); `dlm`'s variance-1e7 start adds −0.5 ln(1e7).
- **Local polynomials** are compared at five fixed points of the regressor
  (KernSmooth's `locpoly` bins the data; StatsPAI and Stata do not).
- **Lowess** is compared in Stata's form (`sp.lowess`, Stata `lowess`) with
  R's span of 2/3; R's `lowess` adds robustness iterations that Stata's
  lacks, so R's fit is printed but not compared.
- **GARCH models** are fitted to returns in percent; the book's SPY series
  differs slightly from the posted `SPY0717.txt` (fGarch's mean 6.04e-4 on
  the posted file against the book's 6.842e-4).
- The machine-learning chapter (4) compares the linear benchmarks, the
  ordered probit of the Walgreens TAQ data and the out-of-sample errors of
  the linear forecasts; the PM2.5 regression, its Q(400) and its forecast
  errors are the book's.

## Not covered

- Nonlinearity and threshold tests without a StatsPAI or Stata command:
  NTS's `thr.test`, `F.test`, `tlrt`, the PRnd test, and the BDS test on
  simulated data (`sp.bds` exists; Stata has no BDS command).
- Examples on R data sets that are not among the book's files (`lynx`,
  `faithful`, `Asthma`, `sundaydemand`), on data downloaded live
  (`quantmod` IBM and Microsoft returns, `Amzn.csv`, `GSPC.csv`, the GDP
  dynamic-factor data) or simulated with R's random numbers.
- R's robust `lowess` (iterations), smoothing splines, wavelets, `bruto`,
  `gam` backfitting and sliced inverse regression (Chapter 3); `npreg`'s
  cross-validated bandwidth (`sp.lpoly(bandwidth="cv")` has it, Stata's
  `lpoly` does not), and `auto.arima`'s order search (Chapter 2; Stata has
  none).
- Neural networks, regression and classification trees, bagging and random
  forests (Chapter 4).
- GLARMA and ACM count models (Chapter 5). The skew-t GARCH fits (fGarch
  `sstd`, with and without leverage, and rugarch's skew-t EGARCH):
  StatsPAI 1.48.0 fits them, but Stata's `arch` has no skewed t
  distribution.
- The time-varying-beta `dlm` model (Chapter 6): `sp.statespace` can fit it,
  but Stata's `sspace` cannot put the regressors in the observation matrix;
  the mixed-frequency and dynamic-factor models.
- The 4-state HMM of the S&P 500 returns and the Viterbi paths (Chapter 7);
  sequential Monte Carlo (Chapter 8).

## Data

```bash
pip install -r ../../requirements.txt
python nts_data.py      # downloads the data once into ~/.cache/nts-data
```

```python
from nts_data import read, scan
gdp = read("GDPC1")             # U.S. real GDP, quarterly, 1947-2015
cu = scan("copper1800t1996")    # a file of numbers, as R's scan() reads it
```

**Where the data come from.** The authors post one zip file of data per
chapter on the book's page at Chicago Booth. [`nts_data.py`](nts_data.py)
downloads the eight files once and unpacks chapter N into
`~/.cache/nts-data/chN/`: 23 MB to download, 102 MB unpacked, almost all of
it the two years of daily stock returns of Chapter 6. `read(name)` reads a
file the way the book's R commands do (`read.table(..., header=T)` for text
files, `read.csv` for CSV; a first line of numbers means no header);
`scan(name)` returns the numbers as R's `scan()` does. The site gives no
version or date, so nothing can be pinned.

41 data sets:

| Ch. | Data sets |
|---:|---|
| 1 | `campy`, `gasfur`, `globaltemp1880-2017`, `PPIACO`, `q-unrate`, `SPY0717`, `ch1/w-coilwti` |
| 2 | `aa-3rv`, `copper1800t1996`, `F-F_6_Portfolios`, `F-F_Factors`, `GDPC1`, `INDPRO`, `m-adip`, `m-precipitationLondon`, `Unempduration` |
| 3 | `GDPC1`, `m-gmsp6708`, `m-riskfree3m-6708`, `OUTMS`, `q-unempdur`, `SN_y_tot_V2.0`, `USSLIND`, `w-gasoil-pc` |
| 4 | `AMZN`, `d-Beijing-1317`, `d-Shanghai-1317`, `GDPC1`, `GSPC`, `taq-wba-cpch-feb06-2017`, `unrate-Sept2017`, `ch4/w-coilwti` |
| 5 | `d-amzn0716`, `taq-edeX`, `taq-JBES2011` |
| 6 | `data_example6_2_FF_example`, `data_example6_3_CPI_UEMP_INDP`, `data_example6_3_GDPuse`, `data_example6_4_GDP_panel_nm`, `returns2012_cleaned` (1.67 M rows), `returns2013_cleaned` (1.68 M rows) |
| 7 | `FF_example`, `sp500` |
| 8 | `SPY0717` |

Files that two chapters share are identical, except `w-coilwti` (weekly WTI
oil prices): Chapter 1's file covers fewer weeks (799 rows) than Chapter 4's
(1,548), so it is read as `ch1/w-coilwti` or `ch4/w-coilwti`.

## Original code

[`original/`](original/): the authors' R commands for Chapters 1-8
(`rcommands_ch1.txt` ... `rcommands_ch8.txt`), from the book's page (8
files). The book's own functions (threshold, Markov switching, state-space
and neural-network models, nonlinearity tests) are in the CRAN package NTS and
are not copied here.

## Gaps

- Some names in the R commands differ from the posted files (`Amzn.csv` is
  `AMZN.csv`, `SP500.csv` is `sp500.csv`, `SPY0717.dat` is `SPY0717.txt`,
  `GDP_panel_nm.dat` is `data_example6_4_GDP_panel_nm.dat`).
- The author's site gives no licence for the data or the commands.
