# Zivot, *Introduction to Computational Finance and Financial Econometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Title card for Introduction to Computational Finance and Financial Econometrics with R" width="180" align="right">

Eric Zivot, *Introduction to Computational Finance and Financial Econometrics with R*
(online draft). <https://bookdown.org/compfinezbook/introFinRbook/>. The R code of the
chapters that compute something from data or from the book's inputs is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata (StatsPAI 1.51.1): 96 of 96 results identical (✅).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).
The bootstrap results are ✅ because Python and Stata use the same resamples (see below), not
the book's R resamples.

## Run it

```bash
pip install statspai jupytext
python zcf_data.py                 # downloads the data once; writes CSV copies for Stata
python ch08_bootstrap.py           # or open notebooks/ch08_bootstrap.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch08.do`, after
`python zcf_data.py`); they read the CSV copies in `~/.cache/zcf-data/csv` (or `$ZCF_CACHE/csv`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Return calculations](ch01_return_calculations.py) | [ipynb](notebooks/ch01_return_calculations.ipynb) | [do](stata/ch01.do) | 10/10 ✅ |
| 2 | [Review of random variables (normal and t areas, VaR)](ch02_random_variables.py) | [ipynb](notebooks/ch02_random_variables.ipynb) | [do](stata/ch02.do) | 8/8 ✅ |
| 5 | [Descriptive statistics for financial data](ch05_descriptive_statistics.py) | [ipynb](notebooks/ch05_descriptive_statistics.ipynb) | [do](stata/ch05.do) | 13/13 ✅ |
| 7 | [Estimating the GWN model](ch07_gwn_estimation.py) | [ipynb](notebooks/ch07_gwn_estimation.ipynb) | [do](stata/ch07.do) | 8/8 ✅ |
| 8 | [Delta method, jackknife and bootstrap](ch08_bootstrap.py) | [ipynb](notebooks/ch08_bootstrap.ipynb) | [do](stata/ch08.do) | 22/22 ✅ |
| 9 | [Hypothesis testing in the GWN model](ch09_hypothesis_testing.py) | [ipynb](notebooks/ch09_hypothesis_testing.ipynb) | [do](stata/ch09.do) | 14/14 ✅ |
| 12 | [Portfolio theory with matrix algebra](ch12_portfolio_matrix_algebra.py) | [ipynb](notebooks/ch12_portfolio_matrix_algebra.ipynb) | [do](stata/ch12.do) | 12/12 ✅ |
| 14 | [Portfolio risk budgeting](ch14_risk_budgeting.py) | [ipynb](notebooks/ch14_risk_budgeting.ipynb) | [do](stata/ch14.do) | 3/3 ✅ |
| 16 | [Estimating the single index model](ch16_single_index_model.py) | [ipynb](notebooks/ch16_single_index_model.ipynb) | [do](stata/ch16.do) | 6/6 ✅ |

Chapter numbers are the online draft's. Each script names, at its top, the R lines it follows,
the StatsPAI function and the Stata command, and what it leaves out.

**How the numbers compare with the book.** The data-based estimates (means, variances,
quantiles, autocorrelations, rolling statistics, delta-method and jackknife standard errors,
portfolio weights, single index betas) are the book's. Where the book draws R random numbers
the numbers differ from the book's, and Python and Stata share one set of draws instead:

- the bootstraps of Chapters 8 and 9: `zcf_data.boot_indices()` draws the resamples (NumPy,
  seed 123), `sp.bootstrap(..., indices=)` uses them, and `zcf_data.py` writes them to
  `<cache>/csv/boot_*.csv`, where the do-files read them;
- the 60 simulated returns of §9.3: drawn with NumPy (`zcf_data.sim_returns()`), written to
  `<cache>/csv/sim60.csv`.

Decisions taken in porting, where the book's code is incomplete or wrong:

- §8.3 sets `SRhat = muhatS - r.f` (no division by σ̂, unlike its formula); `ex8_3_sr`
  reproduces the code and adds the ratio as `sr_ratio`.
- §12.5 uses a tangency weight vector `t.vec` that the code never defines; the text's formula
  (the one `tangency.portfolio` uses) is filled in.
- §9.11 runs the five VaR bootstraps one after the other without a new `set.seed`; here each
  starts from seed 123.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `quantile(x)` (type 7) | `sp.sumstats(..., percentile_method="linear", output="numeric")` | the default rule is Stata's; `output="numeric"` returns numbers, the default table is text |
| `skewness`, `kurtosis` (PerformanceAnalytics) | `sp.sumstats` moments, kurtosis − 3 | PerformanceAnalytics reports excess kurtosis |
| `acf(cbind(x, y))` cross-lag correlations | `sp.xcorr(x, y, lags=1)`: lag +1 is `cor(x[t+1], y[t])` | the sign convention of the lags |
| `rollapply(x, 24, mean / sd / cor)` | `sp.rolling("y ~ 1")` (intercept, RMSE); `sp.rolling("y ~ x")` (correlation from R²) | no rolling-moment function |
| `car::deltaMethod(theta, g, V)` | `sp.nlcom((b, V), "mu+sigma*invnormal(0.05)")` | the pair (θ̂, V̂) is posted directly, as `ereturn post b V` |
| `bootstrap::jackknife`, `boot()` | `sp.jackknife`, `sp.bootstrap(..., indices=)`; `BootstrapResult.bias` | the resamples are passed in, so Stata can use the same ones |
| `jarque.bera.test(x)` | `sp.jarque_bera(df, "x")` | its kurtosis is the raw moment ratio (subtract 3); `sp.sktest` is D'Agostino |
| IntroCompFinR portfolio functions, risk budgets | NumPy closed forms in the scripts | StatsPAI 1.48.0 has no portfolio or risk-budgeting functions |

## Not covered

- Chapters with no estimation or only R random draws: 3 (matrix algebra review), 4 (theoretical
  ACFs and `arima.sim` paths), 6 (simulating GWN returns), 10 (simulated ARCH/GARCH paths),
  15 (statistical analysis of portfolios on `rmvnorm` draws); the Monte Carlo studies of §7.6
  and §8.7; the random portfolios of §12.1; the simulated single index model of §16.1.
- Chapter 11 (two-asset portfolio arithmetic on typed-in numbers): the same formulas as
  Chapter 12, which is covered; no StatsPAI function is involved.
- Chapter 13 (portfolios without short sales): quadratic programs (`quadprog::solve.QP`), no
  StatsPAI counterpart.
- `boot.ci` intervals (normal, percentile, BCa): `sp.bootstrap(ci_method=)` has the three, but
  its normal interval is not bias-corrected and its percentiles use NumPy's linear rule, not
  `boot.ci`'s (R + 1)α order statistics; Stata's `estat bootstrap` follows a third rule, so
  there is no common reference.
- All plots and tables, and the Yahoo downloads of Chapter 1 (see Gaps).

## Data

```bash
pip install -r ../../requirements.txt
python zcf_data.py      # downloads the data once into ~/.cache/zcf-data
```

```python
from zcf_data import read
msft = read("msftDailyPrices")     # daily adjusted closing prices, indexed by date
```

**Where the data come from.** The draft loads its data from the author's R package IntroCompFinR
(`data(msftDailyPrices)`, `data(VanguardPrices)`, ...). [`zcf_data.py`](zcf_data.py) downloads the
package's data files from the author's repository, github.com/ezivot/introcompfinr, at commit
`b5bf610`, and reads them with `rdata` (R is not needed). The values and dates were checked against
R's own reading of the files. The chapters derive everything else (simple and continuously
compounded returns, monthly series, `siRetS`, ...) from these prices.

16 data sets, 0.5 MB:

| Data set | Rows × cols | Period | Content |
|---|---|---|---|
| `amznDailyPrices` | 4277 × 1 | 1998-01-02 – 2014-12-31 | Amazon, daily adjusted close |
| `baDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Boeing |
| `costDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Costco |
| `jwnDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Nordstrom |
| `msftDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Microsoft |
| `sbuxDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Starbucks |
| `sp500DailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | S&P 500 index |
| `VanguardPrices` | 240 × 6 | 1995-01 – 2014-12 | monthly prices of six Vanguard funds (vfinx, veurx, veiex, vbltx, vbisx, vpacx) |
| `…2020` (8 sets) | up to 7051 × 1; 312 × 5 | to 2020-12 | the same series extended to 2020 (not used by the draft or the Quarto source) |

Chapters 1, 5–9, 13 and 16 use the daily prices; Chapters 11–13 use `VanguardPrices`. Chapters 2–4
(probability, matrix algebra, time-series concepts), 10 (GARCH), 14 (risk budgeting) and 15
(portfolio statistics) use simulated data or numbers typed into the code.

## Original code

[`original/`](original/), 51 files:

- `chNN-*.R`: the R code printed in the 16 chapters of the online draft, one file per chapter, with a
  `---- section` comment before each block;
- `quarto/`: the Quarto source (`*.qmd`) of the book's next edition, github.com/ezivot/IntroFinRbookQuarto
  at a pinned commit;
- `IntroCompFinR/`: the R functions the draft calls (`globalMin.portfolio()`, `tangency.portfolio()`,
  `efficient.frontier()`, ...), from the R-Forge mirror of IntroCompFinR 1.0 (GPL-2). The current
  package on GitHub has renamed them (`globalmin_portfolio()`, ...).

## Gaps

- Chapter 1 downloads Amazon and Google prices for 2007-01-03 to 2020-01-03 live from Yahoo Finance
  (`quantmod::getSymbols`). They are in no package and are not fetched here; a replication would have
  to freeze a copy or use the package's `amznDailyPrices2020`.
- The book carries no licence statement.
