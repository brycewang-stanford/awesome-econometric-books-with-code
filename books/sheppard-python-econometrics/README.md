# Sheppard, *Introduction to Python for Econometrics, Statistics and Data Analysis* — in StatsPAI

Kevin Sheppard, *Introduction to Python for Econometrics, Statistics and Data Analysis*, 5th
edition (2021). <https://www.kevinsheppard.com/teaching/python/notes/>. Most of the notes teach
Python itself (NumPy, pandas, flow control, performance). The examples that estimate something
from data are re-run here with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time.

**Parity with Stata: 57 of 59 results identical (✅), 1 ⚠️, 1 ❌.** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-sheppard-python-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-sheppard-python-econometrics-done.md).

## Run it

```bash
pip install statspai jupytext
python pye_data.py                 # downloads the data once; writes CSV copies for Stata
python ch31_examples.py            # or open notebooks/ch31_examples.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch31.do`, after
`python pye_data.py`); they read the CSV copies in `~/.cache/sheppard-data/csv` (or
`$SHEPPARD_CACHE/csv`). `ch31.do` takes about half an hour: Stata's `gmm` computes the derivatives
of 103 moment conditions numerically, and the two-step GMM of §31.3 needs tight tolerances.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 16 | [pandas: the state GDP and NSW examples of §16.6 (group statistics, `describe`, a two-sample t-test)](ch16_pandas.py) | [ipynb](notebooks/ch16_pandas.ipynb) | [do](stata/ch16.do) | 8/8 ✅ |
| 18 | [Custom functions: `olsnw`, OLS with the Newey-West covariance](ch18_functions.py) | [ipynb](notebooks/ch18_functions.ipynb) | [do](stata/ch18.do) | 3/3 ✅ |
| 19 | [Probability and statistics functions: moments, Pearson, Spearman, Kendall, `linregress`](ch19_statistics.py) | [ipynb](notebooks/ch19_statistics.ipynb) | [do](stata/ch19.do) | 6/6 ✅ |
| 21 | [statsmodels: OLS, HC0, formulas, a binomial GLM, a seasonal AR](ch21_statsmodels.py) | [ipynb](notebooks/ch21_statsmodels.ipynb) | [do](stata/ch21.do) | 8/9 ✅, 1 ❌ |
| 22 | [Optimization: nonlinear least squares](ch22_optimization.py) | [ipynb](notebooks/ch22_optimization.ipynb) | [do](stata/ch22.do) | 2/2 ✅ |
| 31 | [Examples: GJR-GARCH, Fama-MacBeth, GMM risk premia](ch31_examples.py) | [ipynb](notebooks/ch31_examples.ipynb) | [do](stata/ch31.do) | 30/31 ✅, 1 ⚠️ |

Chapter numbers are those of the 5th edition. Each script names, at its top, the notes' code it
follows, the StatsPAI function and the Stata command, and what it leaves out.

The ⚠️ is the GJR-GARCH of §31.1: the likelihood is flat at its maximum, the log likelihoods agree to
1e-12 and the estimates to about 2e-7, and the robust standard errors to 1.7e-4 (relative).
The one ❌ is a convention, not a different estimate: for the seasonal AR of §21.4,
`sp.arima` 1.47.0 reports N = 309 (all years; the first 13 only start the seasonal difference)
and Stata 296; the log likelihood and the estimates agree. StatsPAI main adds `n_used` (296).

**How the numbers compare with the notes'.**

- Where the notes use their data files (FTSE 100, Fama-French portfolios, NSW, state GDP) or the
  statsmodels data sets (`statecrime`, `star98`, `sunspots`), the estimates are the notes'.
- Where the notes draw random numbers without a seed (Chapters 19 and 22), the draws here come
  from NumPy with a fixed seed (`pye_data.draws_ch19()`, `draws_ch22()`) and are written to
  CSV for Stata; the numbers differ from the notes', and Python and Stata share one sample.
- §18.3 gives `olsnw` with random data only; it is applied here to the Chapter 31 data (the
  excess return of portfolio S1V1 on the three factors).
- §31.1: the notes start the GJR variance recursion at the sample variance; StatsPAI and Stata
  start it at the mean squared residual, so the estimates differ from the notes' in the third
  digit. Stata writes the threshold term on positive shocks: the notes' α and γ are Stata's
  `arch + tarch` and `−tarch` (`nlcom`).
- §31.2: the notes estimate the covariance of the moments with `np.cov` (divisor T − 1); `sp.gmm`
  and Stata's `gmm` divide by T.
- §31.3: the notes re-evaluate the weight at the second-step estimate for the covariance;
  Stata's `gmm` (and `sp.gmm(sandwich_weight="estimation")`) use the weight of the second step.

**An error in the notes.** §16.6 computes the t-statistic of the training effect as
`(t.mean() - nt.mean()) / sqrt(t.var()/t.count() - nt.var()/nt.count())`: the variances of the
two means are subtracted instead of added, so it prints t = 2.37 where Welch's statistic is 1.46.
The script reports Welch's test (`ttest, unequal`) and prints the notes' number beside it.

## Where the StatsPAI code needed care

| Notes | StatsPAI | Why |
|---|---|---|
| `DataFrame.describe()` quartiles | `sp.sumstats(..., percentile_method="linear", output="numeric")` | type-7 quantiles; Stata side computed in Mata (`summarize, detail` uses another rule) |
| `groupby(...).mean()` by a 0/1 column named `Treated` | `sp.sumstats(by=..., by_labels={0: "0", 1: "1"})` | without `by_labels` the groups are headed `Control` / `Treated` |
| `fit(cov_type='HC0')` | `sp.regress(..., robust="hc0")` | Stata: `ivregress 2sls` without instruments, `vce(robust)` (no small-sample factor) |
| `olsnw` (Bartlett, no N/(N − K)) | `sp.regress(..., robust="hac", hac_lags=L)` | `robust="newey"` is Stata's `newey`, with the factor |
| `stats.spearmanr` p-value | `sp.spearman(...).pvalue` | the t approximation, Stata's `r(p_tdist)`; Stata 18 prints `r(p)` from a beta fit |
| `SARIMAX(..., seasonal_order=(0,1,0,13))` | `sp.arima(order=(1, 0, 0), seasonal_order=(0, 1, 0, 13))` | N counts the 13 years lost to differencing (see above) |
| `arch_model`-style GJR by `fmin_slsqp` | `sp.garch(model="gjr", vce="robust")` | parameters renamed `alpha1`, `gamma1`, `beta1` |
| the Fama-MacBeth GMM covariance, two-step GMM | `sp.gmm(moment_fn, theta0, method=..., small=False)` | `small=False` for Stata's z statistics; `sp.gmm` reports `converged=False` in §31.3 although it is at the minimum; Stata needs `conv_ptol(1e-10) conv_vtol(1e-14)` to get there (problem report E1) |

## Not covered

- Chapters on Python itself, with nothing to estimate: 1–9 (introduction, built-in data types,
  arrays, basic math, basic functions and indexing, special arrays, array functions, importing and
  exporting data, inf/NaN and numeric limits), 10 (logical operators and find), 11 (advanced
  selection), 12 (flow control and exceptions), 13 (code style), 14 (dates and times), 15
  (graphics), 17 (structured arrays), 20 (simulating random variables: draws, no estimation), 23
  (string manipulation), 24 (file system operations), 25 (performance and code optimization), 26
  (Numba), 27 (Cython), 28 (executing code in parallel), 29 (object-oriented programming), 30
  (other Python packages), 32 (quick reference).
- Chapter 16 §16.1–16.5 (pandas data structures, I/O, plots) and the FRED download of §16.6
  (`fred-md` and the recession dates, plots only).
- Chapter 18 §18.1–18.2 and 18.4–18.9 (functions, modules, scope); `olsnw`'s `s2`, the long-run
  variance of the errors, which no StatsPAI function reports.
- Chapter 19 §19.2, the distribution objects of `scipy.stats` (pdf, cdf, ppf, moments) and
  `gamma.fit` (a maximum likelihood fit of a univariate distribution): no StatsPAI counterpart.
  §19.4 `stats.kstest`, the one-sample Kolmogorov–Smirnov test: `sp.ksmirnov` 1.47.0 is two-sample
  only (StatsPAI main adds the one-sample form). `histogram`, `mode`, `corrcoef`.
- Chapter 21 §21.3, a list of other statsmodels models without examples; the `summary()` text.
- Chapter 22 §22.1–22.5 and 22.7: the optimizers themselves (`fmin_bfgs`, `fmin_slsqp` on a
  utility function, `brent`, `fminbound`), nothing estimated.
- Chapter 31: the J test of the 25 alphas in §31.2 (`sp.gmm` 1.47.0 does not store the covariance
  matrix that `sp.test` needs; main does); §31.4, writing tables as LaTeX; the plots.
- No data needed a login or a manual download.

## Data

```bash
python pye_data.py      # downloads the data once into ~/.cache/sheppard-data
```

```python
from pye_data import read
ftse = read("ftse")     # FTSE 100 daily prices, oldest first, indexed by date
```

**Where the data come from.** [`pye_data.py`](pye_data.py) downloads the notes' own data files
from the notes' page and three data sets that ship with statsmodels, from the statsmodels
repository at the tag `v0.14.4`:

| Data set | Rows × cols | Source | Used in |
|---|---|---|---|
| `ftse` (`FTSE_1984_2012.csv`) | 7042 × 6 | <https://www.kevinsheppard.com/files/teaching/python/notes/FTSE_1984_2012.zip> | 31.1 |
| `famafrench` (`FamaFrench.csv`, monthly 1926-07 – 2011-12) | 1026 × 30 | <https://www.kevinsheppard.com/files/teaching/python/notes/FamaFrench.zip> | 18.3, 31.2–31.3 |
| `nsw` (`NSW.xls`, the NSW training experiment) | 722 × 9 | `NSW.xls` in <https://www.kevinsheppard.com/files/teaching/python/notes/code_from_notes.zip> | 16.6 |
| `state_gdp` (`US_state_GDP.xls`) | 51 × 11 | `US_state_GDP.xls` in the same zip | 16.6 |
| `statecrime` | 51 × 7 | <https://raw.githubusercontent.com/statsmodels/statsmodels/v0.14.4/statsmodels/datasets/statecrime/statecrime.csv> | 21.1 |
| `star98` | 303 × 22 | <https://raw.githubusercontent.com/statsmodels/statsmodels/v0.14.4/statsmodels/datasets/star98/star98.csv> | 21.2 |
| `sunspots` | 309 × 2 | <https://raw.githubusercontent.com/statsmodels/statsmodels/v0.14.4/statsmodels/datasets/sunspots/sunspots.csv> | 21.4 |

`read("star98")` names the counts as statsmodels' loader does (`NABOVE`, `NBELOW`). The simulated
samples of Chapters 19 and 22 are `draws_ch19()` and `draws_ch22()`. All files are public; no
login is needed.

## Original code

[`original/`](original/) holds the author's archive of the code in the notes
(`code_from_notes/`, one file per chapter) and the notebooks of the Chapter 31 examples
(`examples/`); see [`original/README.md`](original/README.md) for the sources and the licence
(NCSA for the code; the text of the notes is CC BY-NC-ND 4.0).
