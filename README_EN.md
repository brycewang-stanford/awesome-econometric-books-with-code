<p align="center"><b>English</b> · <a href="README.md">简体中文</a></p>

# Awesome Econometrics Books — with a Python version in StatsPAI

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-in-Python/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-in-Python/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

A curated list of econometrics textbooks whose code is in **Python, R or
Stata**, plus a **Python version of each book written in
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)** and checked
against Stata number by number.

Most econometrics textbooks teach with Stata or R. This repo shows that you
can work through the same book in Python and get **the same coefficients,
standard errors, test statistics and N** as the book's Stata output.

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge Example 15.1. Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

## StatsPAI editions in this repo

| Book | Chapters | Parity with Stata 18 | Start here |
|---|---|---|---|
| Wooldridge, *Introductory Econometrics* (7e) | 2–18, every data example | **349 / 350 identical** | [books/wooldridge-introductory-econometrics](books/wooldridge-introductory-econometrics/) |
| Cunningham, *Causal Inference: The Mixtape* (2021) | 2–10, the book's Stata code | **248 / 248 identical** | [books/causal-inference-mixtape](books/causal-inference-mixtape/) |

Each edition has one Python script per chapter (also as an executed notebook),
the matching Stata do-file, and a parity report. "Identical" means
coefficients, standard errors, N and test statistics agree to a relative
1e-4 or better (mostly 1e-10). Every exception is listed with its cause. The
one open case in Wooldridge is Example 17.5 (Heckman two-step): the
coefficients are identical, but StatsPAI reports N = 428 (the selected sample)
while Stata reports 753 (the probit sample). StatsPAI issues found along the
way are collected in [StatsPAI问题汇总.md](StatsPAI问题汇总.md) (in Chinese).

## The Python version: StatsPAI

Every replication here uses
**[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)**
(`pip install statspai`, Python ≥ 3.10), an open-source Python toolkit for
econometrics and causal inference. Each Stata command becomes a single Python
call, instead of something you assemble from `statsmodels`, `linearmodels` and
hand-written formulas:

| Stata | StatsPAI |
|---|---|
| `regress y x1 x2` | `sp.regress("y ~ x1 + x2", data=df)` |
| `regress y x1 x2, robust` | `sp.regress("y ~ x1 + x2", data=df, robust="hc1")` |
| `estat hettest, rhs iid` | `sp.estat(model, "hettest")` |
| `ivregress 2sls y (x = z), small` | `sp.ivreg("y ~ (x ~ z)", data=df)` |
| `xtreg y x, fe` / `xtreg y x, re` | `sp.panel(df, "y ~ x", entity="id", time="t", method="fe")` |
| `prais y x, corc` · `reg3` | `sp.prais(...)` · `sp.three_sls(...)` |
| `logit` · `probit` · `tobit` · `heckman` · `truncreg` | `sp.logit` · `sp.probit` · `sp.tobit` · `sp.heckman` · `sp.truncreg` |
| `teffects psmatch` | `sp.match(df, y=..., treat=..., covariates=..., method="psm")` |
| `rdrobust y x, c(0.5)` · `rddensity` | `sp.rdrobust(df, y="y", x="x", c=0.5)` · `sp.rddensity(...)` |
| `synth y …, trunit(48) trperiod(1994)` | `sp.synth(df, outcome="y", unit=..., time=..., treated_unit=48, treatment_time=1994)` |
| `bacondecomp` | `sp.bacon_decomposition(...)` |

Each chapter script names the Stata command above every StatsPAI call, and
each book's README lists its chapters and known differences. The scripts are
plain Python in [jupytext](https://jupytext.readthedocs.io/) percent format.
You can run them as scripts, open them as notebooks in VS Code or Jupyter, or
read the executed notebooks in `notebooks/`.

## The list

🐍 Python · 📘 R · 📊 Stata · 🆓 free to read online ·
**StatsPAI** = runnable StatsPAI code in this repo, with its parity score against Stata

- [Introductory and general econometrics](#introductory-and-general-econometrics)
- [Causal inference and program evaluation](#causal-inference-and-program-evaluation)
- [Microeconometrics and panel data](#microeconometrics-and-panel-data)
- [Time series and forecasting](#time-series-and-forecasting)
- [Financial econometrics](#financial-econometrics)
- [Programming for economists and related texts](#programming-for-economists-and-related-texts)

## Introductory and general econometrics

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | data: [Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) | | [✅ 7e](books/wooldridge-introductory-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | 🐍 [code](https://github.com/danielbr2/U.FIE) | 🆓 | |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | 📘 | 🆓 | |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) (companion to Stock & Watson) | Hanck, Arnold, Gerber, Schmelzer | 📘 [code](https://github.com/mca91/EconometricsWithR) | 🆓 | |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | 📘📊 supplements | | |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) (for POE 4e) | Colonescu | 📘 [data](https://github.com/ccolonescu/PoEdata) | 🆓 | |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | 📊 [files](https://www.stata.com/texts/s4poe5/) | | |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | 📘📊 + MATLAB | | |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | 📘 | | |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | 📘 [AER](https://cran.r-project.org/package=AER) | | |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | 📊 [data](https://www.stata-press.com/data/imeus2.html) | | |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | 🐍📘📊 [code](https://github.com/gabors-data-analysis/da_case_studies) | | |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | 🐍📘 + Excel | 🆓 | |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | 📘 [site](https://sites.google.com/view/microeconometricswithr/) | | |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata ed. 2021) | Imai | 📘📊 | | |

## Causal inference and program evaluation

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Causal Inference: The Mixtape*](https://mixtape.scunning.com/) (2021; 2nd ed. *The Remix* online) | Cunningham | 🐍📘📊 [code](https://github.com/scunning1975/mixtape) | 🆓 | [✅](books/causal-inference-mixtape/) |
| [*The Effect*](https://theeffectbook.net/) (2e, 2025) | Huntington-Klein | 🐍📘📊 [code](https://github.com/NickCH-K/causalbook) | 🆓 | |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | 🐍 [code](https://github.com/matheusfacure/python-causality-handbook) | 🆓 | |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | 🐍 [code](https://github.com/matheusfacure/causal-inference-in-python-code) | | |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | 🐍📘📊 [community](https://github.com/vikjam/mostly-harmless-replication) | | |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | 📊 [do-files](https://www.masteringmetrics.com/resources/) | | |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | 🐍📘📊 + SAS | 🆓 | |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | 🐍📘📊 [code](https://github.com/rdpackages-replication/CIT_2020_CUP) | 🆓 | |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | 🐍📘 [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | 🆓 | |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | 📘 [code](https://github.com/r-causal/causal-inference-in-R) | 🆓 | |

## Microeconometrics and panel data

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 2 vols) | Cameron, Trivedi | 📊 [data](https://www.stata-press.com/data/mus2.html) | | |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | 📊 [programs](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) | | |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | 📘 [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) | | |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | 📊 SPost13 | | |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | 📊 [data](https://www.stata-press.com/data/mlmus4.html) | | |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | 📊 [data](https://www.stata-press.com/data/ivrm2.html) | | |

## Time series and forecasting

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | 📘 [fpp3](https://github.com/robjhyndman/fpp3) · 🐍 | 🆓 | |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | 📘 [astsa](https://github.com/nickpoison/astsa) | | |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | 📊 [data](https://www.stata-press.com/data/itsus1r.html) | | |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | 📘 | | |

## Financial econometrics

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | 🐍📘📊 + EViews guides | | |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | 🐍📘 [code](https://github.com/tidy-finance/website) | 🆓 | |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | 📘 | | |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | 📘 | | |

## Programming for economists and related texts

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | 🐍 [code](https://github.com/bashtage/python-introduction) | 🆓 | |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | 🐍 | 🆓 | |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | 🐍 + Julia | 🆓 | |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | 🐍📘 [ISLP](https://github.com/intro-stat-learning/ISLP) | 🆓 | |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | 📘 + Stan | 🆓 | |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | 🐍 [code](https://github.com/gdsbook/book) | 🆓 | |

## How parity is checked

1. The do-files in `stata/` run every example in Stata 18 and export each
   coefficient, standard error, N and test statistic with two small helpers
   ([`tools/stata`](tools/stata)).
2. [`tools/compare.py`](tools/compare.py) runs the Python scripts. It collects
   every result named after an example (`ex8_4`, `ex15_5_robust`, …) and
   compares it with the Stata export, term by term.
3. ✅ means the largest relative difference is ≤ 1e-4, the float storage limit
   of `.dta` data. ⚠️ means ≤ 1e-2, and ❌ means anything larger. Every ⚠️ or
   ❌ gets a written reason. The code is never tuned to force a match.

The Stata results are committed, so the [CI workflow](.github/workflows/parity.yml)
re-runs every book against the latest StatsPAI release on every push and every
week, without needing Stata. A StatsPAI release that changes a number breaks
the build.

## Quick start

```bash
git clone https://github.com/brycewang-stanford/awesome-econometric-books-in-Python.git
cd awesome-econometric-books-in-Python
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Python ≥ 3.10

# run one chapter
.venv/bin/python books/wooldridge-introductory-econometrics/ch15_iv_2sls.py

# re-check a whole book against Stata
.venv/bin/python tools/compare.py books/wooldridge-introductory-econometrics

# build the notebooks
.venv/bin/python tools/build_notebooks.py books/wooldridge-introductory-econometrics
```

## Repository layout

```text
books/<book>/
├── README.md          chapter index, Stata → StatsPAI command map, known differences
├── chNN_<topic>.py    one StatsPAI script per chapter (jupytext percent format)
├── notebooks/         the same scripts, executed
├── stata/chNN.do      the reference run in Stata
└── parity/            Stata's exported numbers and PARITY.md
tools/
├── compare.py         StatsPAI vs Stata, example by example
├── build_notebooks.py scripts → executed notebooks
└── stata/             pex / psc: export Stata estimates to CSV
```

## Contributing

New books for the list and new StatsPAI chapters are welcome: see
[CONTRIBUTING.md](CONTRIBUTING.md). If StatsPAI gets a number wrong,
please open an issue at
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI/issues) with a
minimal reproduction.

## License

Code: [MIT](LICENSE). The books belong to their authors and publishers. This
repository reproduces no book text, only code that re-runs the published
examples on the public data.
