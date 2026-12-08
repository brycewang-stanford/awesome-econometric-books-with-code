# Cameron, *Analysis of Economics Data* — in StatsPAI

<img src="cover.jpg" alt="Cover of Analysis of Economics Data" width="180" align="right">

A. Colin Cameron, *Analysis of Economics Data: An Introduction to Econometrics* (2022).
<https://cameron.econ.ucdavis.edu/aed/>

The author's Stata do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. Chapter 13, which has no do-file,
follows the metricsAI Python notebook that the book's site links to.

**Parity with Stata: 358 of 361 results identical, 1 within 1e-2, and 2
Bayesian posterior means within Monte Carlo error; none differ.** Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-cameron-analysis-economics-data-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-cameron-analysis-economics-data-done.md).
The porting plan is in [`PORTING.md`](PORTING.md).

## Run it

```bash
pip install statspai jupytext
python aed_data.py                 # downloads the book's data once
python ch08_case_studies_bivariate.py   # or open notebooks/ch08_case_studies_bivariate.ipynb
```

The Stata reference run reads the same files from the cache
(`stata/aed_setup.do`). Chapters 3, 6 and 16 simulate data: the scripts
draw the random numbers once with NumPy and write them to
`~/.cache/aed-data/csv/`, and the do-files read them, so run those
scripts before their do-files.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1–2 | [Univariate data summary](ch02_univariate_summary.py) | [ipynb](notebooks/ch02_univariate_summary.ipynb) | [do](stata/ch02.do) | 14/14 ✅ |
| 3 | [The sample mean](ch03_sample_mean.py) | [ipynb](notebooks/ch03_sample_mean.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [Statistical inference for the mean](ch04_inference_mean.py) | [ipynb](notebooks/ch04_inference_mean.ipynb) | [do](stata/ch04.do) | 12/12 ✅ |
| 5 | [Bivariate data summary](ch05_bivariate_summary.py) | [ipynb](notebooks/ch05_bivariate_summary.ipynb) | [do](stata/ch05.do) | 19/19 ✅ |
| 6 | [The least squares estimator](ch06_least_squares.py) | [ipynb](notebooks/ch06_least_squares.ipynb) | [do](stata/ch06.do) | 8/8 ✅ |
| 7 | [Inference for bivariate regression](ch07_inference_bivariate.py) | [ipynb](notebooks/ch07_inference_bivariate.ipynb) | [do](stata/ch07.do) | 11/11 ✅ |
| 8 | [Case studies for bivariate regression](ch08_case_studies_bivariate.py) | [ipynb](notebooks/ch08_case_studies_bivariate.ipynb) | [do](stata/ch08.do) | 29/29 ✅ |
| 9 | [Models with natural logarithms](ch09_logs.py) | [ipynb](notebooks/ch09_logs.ipynb) | [do](stata/ch09.do) | 13/13 ✅ |
| 10 | [Data summary for multiple regression](ch10_multiple_summary.py) | [ipynb](notebooks/ch10_multiple_summary.ipynb) | [do](stata/ch10.do) | 12/12 ✅ |
| 11 | [Inference for multiple regression](ch11_inference_multiple.py) | [ipynb](notebooks/ch11_inference_multiple.ipynb) | [do](stata/ch11.do) | 8/8 ✅ |
| 12 | [Further topics in multiple regression](ch12_further_topics.py) | [ipynb](notebooks/ch12_further_topics.ipynb) | [do](stata/ch12.do) | 14 ✅ · 2 🎲 |
| 13 | [Case studies for multiple regression](ch13_case_studies_multiple.py) | [ipynb](notebooks/ch13_case_studies_multiple.ipynb) | [do](stata/ch13.do) | 26/26 ✅ |
| 14 | [Regression with indicator variables](ch14_indicators.py) | [ipynb](notebooks/ch14_indicators.ipynb) | [do](stata/ch14.do) | 47/47 ✅ |
| 15 | [Regression with transformed variables](ch15_transformed.py) | [ipynb](notebooks/ch15_transformed.ipynb) | [do](stata/ch15.do) | 32/32 ✅ |
| 16 | [Checking the model and data](ch16_checking_model.py) | [ipynb](notebooks/ch16_checking_model.ipynb) | [do](stata/ch16.do) | 39 ✅ · 1 ⚠️ |
| 17 | [Panel data, time series data, causation](ch17_panel_ts_causation.py) | [ipynb](notebooks/ch17_panel_ts_causation.ipynb) | [do](stata/ch17.do) | 69/69 ✅ |

What the differences are:

- 🎲 `sec12_8_bayes_k`, `sec12_8_bayes`: Bayesian regressions
  (`bayes: regress`) with Stata's default priors; Stata samples by
  adaptive Metropolis–Hastings and `sp.bayes_regress` by Gibbs sampling,
  so the posterior means agree within Monte Carlo error, not exactly.
- ⚠️ `sec16_8_av`: the added-variable regression of residuals on
  residuals; the slope and the standard errors match to 1e-15, but the
  constant is zero up to rounding on both sides (2e-16 against −6e-17).

How the port differs from the book:

- **Simulations** (Chapters 3, 6, 16): the book draws in Stata with
  `set seed`; here the draws come from NumPy and Stata reads them, so the
  simulated numbers are not the book's. The book's saved simulation
  results (`cointossmeans`, `generatedregressions`, `censusregressions`)
  are used as they are.
- **Chapter 13** has no do-file; [`stata/ch13.do`](stata/ch13.do) was
  written from the notebook's pyfixest calls (HC1 → `vce(robust)`, NW →
  `newey`, CRV1 → `vce(cluster)`, IV HC1 → `ivregress 2sls, vce(robust)
  small`).
- **Workarounds for StatsPAI 1.47.0** (both fixed on StatsPAI main, not
  yet released): `sp.panel` refuses a time variable that is also a
  regressor (`season` in Chapter 17), so a copy of it is passed as
  `time=`; `sp.xtsum` fails when the panel id is among the variables, so
  the id is summarized through a copy. Clustered standard errors after
  `sp.panel` use `ssc="stata"` to get Stata's G/(G − 1) factor.

Not covered: `lowess` (Figure 5.7; StatsPAI has no LOWESS smoother), the
figures and plots (box plots, histograms, `rvpplot`, `cprplot`, `avplot`;
the numbers behind the diagnostic plots are compared), the tables of
critical values and approximations (`invttail`, `invFtail`, ln(1 + x) ≈ x),
`xtdescribe`, and the exercises' data sets.

## Data

```bash
pip install -r ../../requirements.txt
python aed_data.py      # downloads the data once into ~/.cache/aed-data
```

```python
from aed_data import read
df = read("house")
```

Cameron publishes the data on the book's site: the main text's data sets at
<https://cameron.econ.ucdavis.edu/aed/aeddata.html>, the exercises' at
<https://cameron.econ.ucdavis.edu/aed/aedexercisesdata.html>, and where each came from at
<https://cameron.econ.ucdavis.edu/aed/aeddatasources.html>. [`aed_data.py`](aed_data.py)
downloads them file by file (10 MB). A data set is named by its file name without `AED_` and the
extension, in lower case (`read("house")` reads `AED_HOUSE.DTA`). `psidf3050` is the PSID extract
`AED_psidf3050.dat`, read with the column positions of `AED_psidf3050.sas`. Stata value labels are
not applied unless `read(name, labels=True)`.

Main text (Chapters 1–17), in the order of first use, then the exercises:

| Data set | Rows × columns |
|---|---|
| `house` | 29 × 8 |
| `earnings` | 171 × 4 |
| `realgdppc` | 245 × 12 |
| `healthcategories` | 13 × 4 |
| `fishing` | 1,182 × 17 |
| `monthlyhomesales` | 193 × 9 |
| `cointossmeans` | 400 × 3 |
| `censusagemeans` | 100 × 3 |
| `gasprice` | 32 × 2 |
| `earningsmale` | 191 × 4 |
| `generateddata` | 5 × 4 |
| `generatedregressions` | 400 × 6 |
| `censusregressions` | 400 × 5 |
| `health2009` | 34 × 13 |
| `capm` | 354 × 13 |
| `gdpunemploy` | 59 × 5 |
| `sp500index` | 93 × 3 |
| `api99` | 807 × 17 |
| `cobbdouglas` | 24 × 7 |
| `phillips` | 66 × 14 |
| `autosmpg` | 26,995 × 21 |
| `healthinsexp` | 20,203 × 29 |
| `healthaccess` | 1,071 × 26 |
| `incumbency` | 1,390 × 9 |
| `institutions` | 64 × 35 |
| `psidf3050` | 4,856 × 9 |
| `earnings_complete` | 872 × 45 |
| `democracy` | 131 × 16 |
| `nba` | 286 × 65 |
| `returnstoschooling` | 3,010 × 101 |
| `interestrates` | 397 × 19 |
| `priceearningsratio` | 140 × 4 |
| `ausregwealth` | 517 × 9 |
| `stockindex` | 671 × 5 |
| `gdpaustralia` | 215 × 5 |
| `dietoss` | 400 × 3 |
| `onetwothree` | 400 × 3 |
| `tdist4` | 1,000 × 3 |
| `tdist25` | 1,000 × 3 |
| `naep` | 51 × 5 |
| `kneereplace` | 167 × 6 |
| `spotforward` | 682 × 7 |
| `doctorvisits` | 5,190 × 19 |
| `homepriceindex` | 273 × 25 |
| `anscombe` | 11 × 8 |
| `salarysat` | 876 × 12 |
| `galton` | 928 × 2 |
| `house2015` | 32 × 6 |
| `health2018` | 37 × 12 |
| `electricityprice` | 335 × 9 |
| `advertising` | 200 × 11 |
| `covidfall2020` | 50 × 4 |
| `pharvis` | 27,753 × 12 |
| `surveydata` | 191 × 7 |
| `api2006` | 773 × 7 |
| `electricitypercap` | 30 × 2 |
| `usmanufacturing` | 153 × 9 |

## Original code

[`original/`](original/): 62 files —

- [`R/`](original/R/): the author's R programs, Chapters 1–11, 15, 16;
- [`stata/`](original/stata/): the Stata do-files, Chapters 1–12, 14–17;
- [`gretl/`](original/gretl/): the Gretl scripts, Chapters 1–11, 14–16;
- [`metricsai/`](original/metricsai/): the Python notebooks of Carlos Mendez's metricsAI project
  (<https://github.com/quarcs-lab/metricsai>), which the book's site links to as its Python
  companion — one notebook per chapter (pinned to commit `85e53fb`).

## Gaps

None known for the main text. The exercises' data sets are downloaded but
not used.
