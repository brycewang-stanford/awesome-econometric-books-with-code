# Hayashi, *Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Econometrics" width="180" align="right">

Fumio Hayashi, *Econometrics* (Princeton University Press, 2000).
Author's page: <https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics>

Hayashi's empirical applications and exercises (Chapters 1–6, 9 and 10)
are re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata: 108 of 110 results identical, 0 within 1e-2, 2 differ
(both are numbers StatsPAI 1.47.0 cannot compute after `sp.gmm`; the next
release computes them and they match).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-hayashi-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-hayashi-econometrics-done.md).

## Run it

```bash
pip install statspai jupytext
python hy_data.py              # downloads the data once
python ch03_single_gmm.py      # or open notebooks/ch03_single_gmm.ipynb
```

The Stata reference runs in [`stata/`](stata/) read the same hayashir CSV
files from the cache (`python hy_data.py` first).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Finite-sample OLS: returns to scale in electricity (Nerlove)](ch01_finite_sample.py) | [ipynb](notebooks/ch01_finite_sample.ipynb) | [do](stata/ch01.do) | 22/22 ✅ |
| 2 | [Large-sample theory: the Fama regression (Mishkin); WLS on Nerlove's data](ch02_large_sample.py) | [ipynb](notebooks/ch02_large_sample.ipynb) | [do](stata/ch02.do) | 15/15 ✅ |
| 3 | [Single-equation GMM: returns from schooling (Griliches)](ch03_single_gmm.py) | [ipynb](notebooks/ch03_single_gmm.ipynb) | [do](stata/ch03.do) | 15/15 ✅ |
| 4 | [Multiple-equation GMM: translog share equations; the two-year wage system](ch04_multi_gmm.py) | [ipynb](notebooks/ch04_multi_gmm.ipynb) | [do](stata/ch04.do) | 10 ✅ · 2 ❌ |
| 5 | [Panel data: growth on the Summers–Heston data](ch05_panel.py) | [ipynb](notebooks/ch05_panel.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | [Serial correlation: forward exchange rates](ch06_serial_correlation.py) | [ipynb](notebooks/ch06_serial_correlation.ipynb) | [do](stata/ch06.do) | 14/14 ✅ |
| 9 | [Unit roots: the dollar–sterling real exchange rate](ch09_unit_roots.py) | [ipynb](notebooks/ch09_unit_roots.ipynb) | [do](stata/ch09.do) | 10/10 ✅ |
| 10 | [Cointegration: US money demand](ch10_cointegration.py) | [ipynb](notebooks/ch10_cointegration.ipynb) | [do](stata/ch10.do) | 13/13 ✅ |

Chapters 7 and 8 (extremum estimators, examples of maximum likelihood)
have no data set and are not covered; neither is Chapter 11.

**How close to the book.** Where the book's numbers are known they are
reproduced: Nerlove's restricted cost function (0.721, 0.593, −0.007),
the real interest rate of Table 2.1 (mean 0.82, s.d. 2.84,
ρ₁ = −0.101) and the Fama regression (1.015, s.e. 0.112), the Sargan
statistic of Table 3.2 (87.655). hayashir's vignettes cover Chapters 1–4
and 6; the other examples (the later parts of the exercises of Chapters
1–4, and all of Chapters 5, 9 and 10) are written from the book's
applications and the data documentation, and their specifications are
ours. Each chapter script says which is which.

What the differences are:

- ❌ `sec4_7_gamma33_se`, `ex4_1_wald`: StatsPAI 1.47.0 stores no
  covariance matrix in an `sp.gmm` result, so `sp.lincom` (the standard
  error of γ₃₃) and `sp.test` (equal returns to schooling in both years)
  cannot run. StatsPAI's main branch stores it; there both numbers match
  Stata to 4e-8. The scripts already call `sp.lincom` and `sp.test` and
  will pass with the next release.

Worked around (the numbers match, but StatsPAI has no direct function;
listed in the notes on StatsPAI): `sp.sureg` takes no constraints, so the
symmetry-restricted SUR of Table 4.4 is `sp.gmm` with the SUR weight; there
is no linear multiple-equation GMM estimator (`sp.gmm` with stacked
moments); `sp.regress` has no truncated HAC kernel, so Hayashi's
truncated-kernel standard errors of Table 6.2 come from `sp.lrvar`; the C
statistic of Chapter 3 is a difference of two Hansen J statistics; the
sequential-t lag rule and the ADF ρ statistic of Chapter 9 use
`sp.regress`; there is no DOLS estimator, so Chapter 10's DOLS is a
regression on written-out leads and lags. Not compared: the plots, and the
vignette's `vcovHAC(m, lag = 4)` (which ignores `lag` and uses a
quadratic-spectral kernel).

## Data

```bash
pip install -r ../../requirements.txt
python hy_data.py      # downloads the data once into ~/.cache/hayashi-data
```

```python
from hy_data import read, names
df = read("nerlove")   # Chapter 1, Nerlove (1963) electricity cost data
```

Hayashi's page links a zip (a Google Drive file) with the data of the
empirical exercises in Chapters 1–6, 9 and 10. It holds text files without
variable names (`NERLOVE.ASC` and so on) and Excel copies, in one folder
per chapter. Lachlan Deer's R package
[hayashir](https://github.com/lachlandeer/hayashir) (MIT licence) has the
same data as CSV files with variable names.
[`hy_data.py`](hy_data.py) reads hayashir's CSVs, pinned at commit
`753b146`. It also downloads Hayashi's zip and unpacks it into
`~/.cache/hayashi-data/author/` (`author_dir()`), so the two can be compared.
The download is 1.5 MB in all.

| Data set | Ch. | Contents | Rows × cols |
|---|--:|---|--:|
| `nerlove` | 1 | Nerlove (1963), electricity supply costs | 145 × 5 |
| `mishkin` | 2 | Mishkin (1992), inflation and T-bill rates, monthly | 491 × 7 |
| `griliches` | 3 | Griliches (1976), NLS young men wages | 758 × 20 |
| `greene` | 4 | Christensen and Greene (1976), electricity costs 1970 | 99 × 9 |
| `pwt` | 5 | Penn World Table (Summers and Heston), 125 countries 1960–85 | 3,250 × 8 |
| `dm` | 6 | Weekly spot and 30-day forward rates, DM/USD | 778 × 4 |
| `pound` | 6 | The same, GBP/USD | 778 × 4 |
| `yen` | 6 | The same, yen/USD | 778 × 4 |
| `lothiantaylor` | 9 | Lothian and Taylor (1996), dollar–sterling rate and WPIs, 1791–1990 | 200 × 4 |
| `moneydemand` | 10 | US money demand (log M1, log prices, log NNP, interest rate) | 90 × 4 |

## Original code

Hayashi publishes no code. [`original/`](original/) holds the R code of
hayashir (MIT): the vignettes that work through the empirical exercises of
Chapters 1–4 and 6. Its pages for Chapters 5, 7 and 8 only say that the
chapter has no empirical section. It also holds
the scripts that turn Hayashi's text files into the data sets, and the
data sets' documentation.

## Gaps

- hayashir has no code for the exercises that use the Chapter 5, 9 and 10
  data (`pwt`, `lothiantaylor`, `moneydemand`). The examples of these
  chapters here are our specifications, not the book's tables.
- The `pwt` data set is hayashir's reshaping of `SUM_HES.ASC` and
  `COUNTRY.ASC`. Hayashi's `FIXED.ASC` and `sum_hes3.asc` versions are
  only in the author's zip.
