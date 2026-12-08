# Verbeek, *A Guide to Modern Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of A Guide to Modern Econometrics" width="180" align="right">

Marno Verbeek, *A Guide to Modern Econometrics* (5th ed., Wiley, 2017).
Book page: <https://www.wiley.com/en-us/a-guide-to-modern-econometrics-5th-edition-p-9781119401155>

The examples of Chapters 2–10, as Solomon Negash replicates them in R and
Stata, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The 5th edition's data are not
openly available, so the examples use the **2nd edition's** open data
files (see *Data* and *Gaps*): wherever the 5th edition updated a data set,
the numbers differ from its printed tables, but each one is checked
against Stata on the same data.

**Parity with Stata: 123 of 125 results identical, 1 within 1e-2, 1
differs (the observation count of the between estimator; its coefficients
and standard errors are identical).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-verbeek-modern-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-verbeek-modern-econometrics-done.md).

## Run it

```bash
pip install statspai jupytext
python vb_data.py                       # downloads the data once
python ch05_iv_gmm.py                   # or open notebooks/ch05_iv_gmm.ipynb
```

The Stata reference runs in [`stata/`](stata/) read the copies of the
Stata files that `python vb_data.py` puts in `~/.cache/verbeek-data/dta`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [An introduction to linear regression](ch02_linear_regression.py) | [ipynb](notebooks/ch02_linear_regression.ipynb) | [do](stata/ch02.do) | 15/15 ✅ |
| 3 | [Interpreting and comparing regression models](ch03_interpreting_models.py) | [ipynb](notebooks/ch03_interpreting_models.ipynb) | [do](stata/ch03.do) | 15/15 ✅ |
| 4 | [Heteroskedasticity and autocorrelation](ch04_heteroskedasticity_autocorrelation.py) | [ipynb](notebooks/ch04_heteroskedasticity_autocorrelation.ipynb) | [do](stata/ch04.do) | 21/21 ✅ |
| 5 | [Endogenous regressors, IV and GMM](ch05_iv_gmm.py) | [ipynb](notebooks/ch05_iv_gmm.ipynb) | [do](stata/ch05.do) | 8/8 ✅ |
| 6 | [Maximum likelihood (the urn of Figure 6.1)](ch06_maximum_likelihood.py) | [ipynb](notebooks/ch06_maximum_likelihood.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Models with limited dependent variables](ch07_limited_dependent.py) | [ipynb](notebooks/ch07_limited_dependent.ipynb) | [do](stata/ch07.do) | 19/19 ✅ |
| 8 | [Univariate time series models](ch08_univariate_time_series.py) | [ipynb](notebooks/ch08_univariate_time_series.ipynb) | [do](stata/ch08.do) | 15 ✅ · 1 ⚠️ |
| 9 | [Multivariate time series models](ch09_multivariate_time_series.py) | [ipynb](notebooks/ch09_multivariate_time_series.ipynb) | [do](stata/ch09.do) | 24/24 ✅ |
| 10 | [Models based on panel data](ch10_panel_data.py) | [ipynb](notebooks/ch10_panel_data.ipynb) | [do](stata/ch10.do) | 4 ✅ · 1 ❌ |

Chapter 6 of Negash's code plots likelihood functions; only the urn
example is an estimate. Chapter 1 has no code.

What the differences are:

- ❌ `ex10_2_be`: coefficients and standard errors identical;
  `sp.panel(method="be")` reports N as the 545 men (the observations of the
  between regression), Stata's `xtreg, be` the 4,360 person-years.
- ⚠️ `ex8_7_egarch`: the EGARCH likelihood is flat at its maximum;
  StatsPAI's log likelihood is 7e-7 above Stata's (Stata's Newton–Raphson
  cannot meet a tighter tolerance there), and the estimates differ by up to
  5e-4.

Worth knowing:

- Table 5.3: in the data, experience is exactly age − schooling − 6. With
  schooling and experience endogenous and age among the instruments,
  Stata's `ivregress` drops `age76` as collinear and declares the model not
  identified; the `perfect` option restores the (identified) 2SLS
  estimator, which `sp.ivreg` computes directly.
- Table 5.7: iterated GMM is checked against Stata's `gmm, igmm`; the
  continuously updated estimator, which Stata's `gmm` does not offer,
  against the same criterion minimised with Mata's `optimize()`.
- `money.dta`'s variable names are permuted (the column named `m` is
  inflation, and so on); the script and the do-file rename the columns by
  their contents, as Negash's R code does.

Not covered (no open data): Table 2.6 (`madoff`), Tables 3.4–3.5
(`predictsp5`), Tables 5.4–5.6 (`institutions`), the credit-rating models (`credit`),
the ARMA models for inflation in Chapter 8 (`inflation`), Tables 10.3–10.4
(`debtratio`). Also not covered: the intercept-only ordered probit of
the willingness-to-pay data (`sp.oprobit` refuses a model without regressors; shown in closed
form); the simulated figures and other plots.

## Data

```bash
pip install -r ../../requirements.txt
python vb_data.py      # downloads the data once into ~/.cache/verbeek-data
```

```python
from vb_data import read, names
df = read("wages1")    # Chapter 2, wages in the USA
```

The 5th edition's data sets are on Wiley's instructor companion site, which
needs an instructor account. They are not used here. Wiley still serves the
**2nd edition's** data openly on its legacy companion page,
<https://www.wiley.com/legacy/wileychi/verbeek2ed/datasets.html>, as one zip
per data set (Stata, text and EViews files). [`vb_data.py`](vb_data.py)
downloads the 27 zips (1.6 MB) into `~/.cache/verbeek-data` (or
`$VERBEEK_CACHE`) and reads the Stata file of each. They hold 25 distinct
data sets, because `ppp` and `income` are listed under both Chapters 8 and 9
and the files are identical. Wiley's legacy page is not versioned, so
nothing can be pinned.

| Data set | Ch. (2nd ed.) | Contents | Rows × cols |
|---|--:|---|--:|
| `wages1` | 2 | Wages in the USA | 3,294 × 4 |
| `capm2` | 2 | CAPM, industry returns | 516 × 6 |
| `assets2` | 2 | Asset pricing (factor returns) | 528 × 15 |
| `housing` | 3 | House prices in Canada (Windsor) | 546 × 12 |
| `bwages` | 3 | Wages in Belgium | 1,472 × 7 |
| `clothing` | 3 | Fashion stores | 400 × 13 |
| `labour2` | 4 | Labour demand | 569 × 4 |
| `icecream` | 4 | Ice cream consumption | 30 × 5 |
| `forward2c` | 4 | Foreign exchange markets | 276 × 9 |
| `airq` | 4 | Air quality | 30 × 6 |
| `schooling` | 5 | Returns to schooling (Card) | 3,010 × 32 |
| `pricing` | 5 | Intertemporal asset pricing | 418 × 12 |
| `benefits` | 7 | Unemployment benefits | 4,877 × 22 |
| `wtp` | 7 | Willingness to pay | 312 × 11 |
| `patents` | 7 | Patents and R&D expenditures | 181 × 11 |
| `tobacco` | 7 | Expenditures on alcohol and tobacco | 2,724 × 19 |
| `pe` | 8 | Price-earnings ratio | 132 × 5 |
| `ppp` | 8, 9 | Purchasing power parity | 186 × 7 |
| `irates` | 8 | Term structure of interest rates | 531 × 10 |
| `garch` | 8 | Daily exchange rates | 1,867 × 8 |
| `sp500` | 8 | Daily S&P 500 returns | 2,783 × 1 |
| `income` | 8, 9 | Quarterly income and consumption | 58 × 3 |
| `spurious` | 9 | Spurious regression data | 200 × 3 |
| `money` | 9 | Money demand and inflation | 164 × 6 |
| `males` | 10 | NLS panel of young men's wages | 4,360 × 44 |

## Original code

Verbeek publishes no code. [`original/`](original/) holds Solomon Negash's
replications of the 5th edition's examples, from
<https://solomonegash.com/econometrics/verbeek5/>:

- `negash-r/`: R code for Chapters 2–10, one file per web page, with the
  printed output kept as `##` comment lines.
- `negash-stata/`: Stata logs (commands and output) for Chapters 2, 3, 4, 5
  and 10.

Both read the 5th-edition data from a local `Data/` folder, which Negash
does not publish.

## Gaps

- **The 5th edition's data** are behind Wiley's instructor login. The open
  2nd-edition files cover most examples, but some data sets were added or
  updated later and have no open copy. Negash's code reads these 5th-edition
  files that are not on the 2nd-edition page: `capm5`, `madoff`,
  `predictsp5`, `forward5`, `institutions`, `credit`, `inflation`,
  `irates5`, `ppp2`, `priceearnings`, `usd` and `debtratio`. The 2nd edition
  has older versions of some of them (`capm2`, `forward2c`, `irates`, `ppp`,
  `pe`), but their samples differ, so results from them will not match the
  5th edition.
- No code exists for Chapter 1 or Chapter 6 in Stata; Negash's R covers
  Chapter 6.
