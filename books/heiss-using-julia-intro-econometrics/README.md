# Heiss and Brunner, *Using Julia for Introductory Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Using Julia for Introductory Econometrics" width="180" align="right">

Florian Heiss and Daniel Brunner, *Using Julia for Introductory
Econometrics* (1st ed., self-published, 2023). Book site:
<https://urfie.net/> (free to read online; PDF:
<https://urfie.net/downloads/PDF/UJfIE_web.pdf>).

It is the Julia companion to Wooldridge's *Introductory Econometrics*.
The book's code uses GLM.jl, Econometrics.jl,
HypothesisTests.jl, Optim.jl and, in a few scripts, Python's statsmodels
and linearmodels through PyCall. Here every script that produces a number
is redone with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata: all 258 results identical (✅ ≤ 1e-4 relative).**
The comparisons cover coefficients, standard errors (classical, HC0, HAC)
and N; t, F, LM and LR tests, Breusch–Pagan, White, Durbin–Watson,
Breusch–Godfrey (by hand) and RESET; confidence and prediction intervals
and forecasts; standardized coefficients, VIFs, studentized residuals and
LAD; WLS and FGLS; fixed, random and correlated random effects, and first
differences; 2SLS and 3SLS; logit, probit and average partial effects;
Poisson and quasi-Poisson, Tobit, censored, truncated and Heckman
regressions; the ADF test; and every Monte Carlo study of the book. The
full report is in [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI, in Chinese, are in
[`StatsPAI问题汇总-heiss-using-julia-intro-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-heiss-using-julia-intro-econometrics-done.md).

The Python and R editions of the same book are in
[`../heiss-using-python-intro-econometrics`](../heiss-using-python-intro-econometrics/)
and [`../heiss-using-r-intro-econometrics`](../heiss-using-r-intro-econometrics/).
The chapter scripts here follow the Julia scripts, which differ from the
Python edition's in places: White's HC0 standard errors (by hand, in
`calc-white-se.jl`) instead of HC3, Wooldridge's HAC formula
(`calc-hac-se.jl`), RESET with the fitted powers divided by 1000, the long-run
propensity of Example 10.4 by reparametrization, and no ANOVA, Hausman or
clustered-error scripts.

## Run it

```bash
pip install statspai wooldridge jupytext
python ch15_instrumental_variables.py   # or open notebooks/ch15_instrumental_variables.ipynb
python hj_data.py                       # only for the Stata run: writes CSV and .dta copies
```

The do-files in [`stata/`](stata/) read the `.dta` copies that
`python hj_data.py` writes into `~/.cache/heiss-julia-data`, so both
programs see the same numbers.

**Simulations.** Julia, NumPy and Stata draw different random numbers, and
Julia's generator cannot be reproduced in Python. Each chapter script makes
its draws with NumPy, from the seed of the book's script and in the book's
order, and saves them to `<cache>/sim/`; the do-files read them with a small
Mata reader, `hj_draws` in [`stata/hj_setup.do`](stata/hj_setup.do), so the
Monte Carlo results of StatsPAI and Stata are the same. They are close to,
but not equal to, the simulated numbers printed in the book. Run a chapter
script before its do-file. Where the book fits a simple regression 10,000
times, the scripts use its closed form, vectorized over the replications
(`ols_slr` in [`hjfit.py`](hjfit.py)), checked against `sp.regress` on the
first replication.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction: descriptive statistics, distributions, simulation](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 16/16 ✅ |
| 2 | [The simple regression model](ch02_simple_regression.py) | [ipynb](notebooks/ch02_simple_regression.ipynb) | [do](stata/ch02.do) | 22/22 ✅ |
| 3 | [Multiple regression analysis: estimation](ch03_multiple_regression.py) | [ipynb](notebooks/ch03_multiple_regression.ipynb) | [do](stata/ch03.do) | 14/14 ✅ |
| 4 | [Multiple regression analysis: inference](ch04_inference.py) | [ipynb](notebooks/ch04_inference.ipynb) | [do](stata/ch04.do) | 19/19 ✅ |
| 5 | [OLS asymptotics](ch05_asymptotics.py) | [ipynb](notebooks/ch05_asymptotics.ipynb) | [do](stata/ch05.do) | 8/8 ✅ |
| 6 | [Further issues](ch06_further_issues.py) | [ipynb](notebooks/ch06_further_issues.ipynb) | [do](stata/ch06.do) | 21/21 ✅ |
| 7 | [Qualitative regressors](ch07_qualitative.py) | [ipynb](notebooks/ch07_qualitative.ipynb) | [do](stata/ch07.do) | 11/11 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 26/26 ✅ |
| 9 | [Specification and data issues](ch09_specification.py) | [ipynb](notebooks/ch09_specification.ipynb) | [do](stata/ch09.do) | 15/15 ✅ |
| 10 | [Basic regression analysis with time series](ch10_time_series.py) | [ipynb](notebooks/ch10_time_series.ipynb) | [do](stata/ch10.do) | 10/10 ✅ |
| 11 | [Further issues with time series](ch11_time_series_further.py) | [ipynb](notebooks/ch11_time_series_further.ipynb) | [do](stata/ch11.do) | 5/5 ✅ |
| 12 | [Serial correlation and heteroskedasticity in time series](ch12_serial_correlation.py) | [ipynb](notebooks/ch12_serial_correlation.ipynb) | [do](stata/ch12.do) | 12/12 ✅ |
| 13 | [Pooled cross-sections and simple panel data methods](ch13_pooled_panel.py) | [ipynb](notebooks/ch13_pooled_panel.ipynb) | [do](stata/ch13.do) | 9/9 ✅ |
| 14 | [Advanced panel data methods](ch14_panel_methods.py) | [ipynb](notebooks/ch14_panel_methods.ipynb) | [do](stata/ch14.do) | 9/9 ✅ |
| 15 | [Instrumental variables and 2SLS](ch15_instrumental_variables.py) | [ipynb](notebooks/ch15_instrumental_variables.ipynb) | [do](stata/ch15.do) | 13/13 ✅ |
| 16 | [Simultaneous equations models](ch16_simultaneous_equations.py) | [ipynb](notebooks/ch16_simultaneous_equations.ipynb) | [do](stata/ch16.do) | 5/5 ✅ |
| 17 | [Limited dependent variables and sample selection](ch17_limited_dependent.py) | [ipynb](notebooks/ch17_limited_dependent.ipynb) | [do](stata/ch17.do) | 30/30 ✅ |
| 18 | [Advanced time series topics](ch18_advanced_time_series.py) | [ipynb](notebooks/ch18_advanced_time_series.ipynb) | [do](stata/ch18.do) | 13/13 ✅ |

Where the book's own numbers differ from these:

- **Simulations** (Chapters 1, 2, 5, 9, 17, 18): NumPy draws instead of
  Julia's, as above.
- **3SLS** (Example 16.5): the book passes `debiased=true` to linearmodels'
  `IV3SLS`, which divides the cross-equation covariance by n − k (Stata
  `reg3, dfk`). `sp.three_sls` in StatsPAI 1.47.0 divides by n, as Stata's
  default `reg3`, and that is what is compared; the book's estimates
  differ slightly (`nwifeinc` −0.1770 against −0.1882, the others in the
  fourth digit or later) and its standard errors are up to 0.8% larger. StatsPAI's main branch adds
  `three_sls(dfk=True)`, which reproduces the book's numbers exactly.
- **Cochrane–Orcutt** (Example 12.5): the book calls statsmodels'
  `GLSAR.iterative_fit`, which estimates ρ by Yule–Walker; `sp.prais(...,
  method="corc")` and Stata's `prais, corc` use the residual regression,
  so the book's numbers differ slightly.
- **LAD** (`LAD.jl`): the coefficients are the book's; the standard errors
  compared are Stata's `qreg` defaults, not those of QuantileRegressions.jl.

Not covered:

- **Chapter 1's Julia tutorial** (objects, arrays, dictionaries,
  DataFrames.jl, Plots.jl, loops, functions, computational speed, PyCall)
  and **Chapter 19** (Julia scripts, log files, Jupyter): they teach the
  language and estimate nothing.
- **The four scripts that download share prices from Yahoo Finance**
  (`Import-StockData.jl`, `Example-StockData.jl`, `Example-EffMkts.jl`,
  `Example-ARCH.jl`): Yahoo revises its adjusted prices, so there is no
  fixed number to compare with. Example 11.4 and the ARCH regression of
  Example 12.9 are covered with the book's NYSE data.
- **Figures that only draw a formula.** The figures of data and of
  simulations are kept.

## Data

```bash
pip install -r ../../requirements.txt
python hj_data.py      # writes CSV and .dta copies into ~/.cache/heiss-julia-data
```

```python
from hj_data import read, names
df = read("wage1")
```

The Julia scripts load Wooldridge's data sets with the Julia package
WooldridgeDatasets. [`hj_data.py`](hj_data.py) takes the same data sets
from the Python package `wooldridge`, already in `requirements.txt`, with no
download. Both packages are ports of the R package wooldridge. The list in
`hj_data.py` holds every `wooldridge("...")` call in the scripts: 37 data
sets, the same ones the Python edition uses. Three files the scripts expect
in a local `data/` folder are downloaded once into
`~/.cache/heiss-julia-data` (or `$HEISS_JULIA_CACHE`). These are `sales.csv`
and `sales.txt` (Chapter 1) from the book's site, and `CPS1985.csv`
(Chapter 7, R's `AER::CPS1985`) from the Rdatasets archive at a fixed
commit. `path(name)` writes a CSV copy of any data set, 4.2 MB for all 40.

| Source | Data sets |
|---|---|
| `wooldridge` (PyPI) | `401k`, `401ksubs`, `affairs`, `attend`, `audit`, `barium`, `bwght`, `card`, `ceosal1`, `cps78_85`, `crime1`, `crime2`, `crime4`, `fertil3`, `gpa1`, `gpa2`, `gpa3`, `hprice1`, `hprice2`, `hseinv`, `intdef`, `inven`, `jtrain`, `kielmc`, `lawsch85`, `meap93`, `mlb1`, `mroz`, `nyse`, `phillips`, `prminwge`, `rdchem`, `recid`, `smoke`, `vote1`, `wage1`, `wagepan` |
| urfie.net | `sales` (6 × 4), `sales_txt` (6 × 4) |
| Rdatasets (AER) | `CPS1985` (534 × 11) |

## Original code

[`original/`](original/) holds the authors' Julia scripts, 204 `.jl` files
in one folder per chapter, from the book's download zip
(<https://urfie.net/downloads/JlSource/UJfIE-downloads.zip>). The same code
is on GitHub in [danielbr2/U.FIE](https://github.com/danielbr2/U.FIE/tree/main/Julia).
The zip also holds the Python and R versions of Chapter 1's speed
comparison and Chapter 19's Jupyter example.

## Gaps

- Four scripts download stock prices from Yahoo Finance at run time:
  `01/Import-StockData.jl`, `10/Example-StockData.jl`,
  `11/Example-EffMkts.jl` and `12/Example-ARCH.jl`. Those series can change
  and are not stored here.
- The Julia package WooldridgeDatasets and the Python package `wooldridge`
  are separate ports of the same R data. That they match value for value
  has not been checked.
