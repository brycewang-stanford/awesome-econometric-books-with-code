# Awesome Econometric Books in Python

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-in-Python/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-in-Python/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

A curated list of econometrics textbooks that come with code, plus a
**Python version of each book written in
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)**, and every example
is checked against Stata number by number.

Most econometrics textbooks teach with Stata or R. This repo shows you can
work through the same book in Python and get **the same coefficients,
standard errors, test statistics and N** as the book's Stata output.

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge Example 15.1 — Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

---

## Contents

- [The Python version: StatsPAI](#the-python-version-statspai)
- [Books with a StatsPAI version](#books-with-a-statspai-version)
- [The list](#the-list)
- [How parity is checked](#how-parity-is-checked)
- [Quick start](#quick-start)
- [Contributing](#contributing)

---

## The Python version: StatsPAI

Every replication here uses **[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)**
(`pip install statspai`, Python ≥ 3.10), an open-source Python toolkit for
econometrics and causal inference. The point is to give each Stata command a
single Python call, instead of assembling it from `statsmodels`, `linearmodels`
and hand-written formulas:

| Stata | StatsPAI |
|---|---|
| `regress y x1 x2` | `sp.regress("y ~ x1 + x2", data=df)` |
| `regress y x1 x2, robust` | `sp.regress("y ~ x1 + x2", data=df, robust="hc1")` |
| `estat hettest, rhs iid` | `sp.estat(model, "hettest")` |
| `ivregress 2sls y (x = z), small` | `sp.ivreg("y ~ (x ~ z)", data=df)` |
| `xtreg y x, fe` / `xtreg y x, re` | `sp.panel(df, "y ~ x", entity="id", time="t", method="fe")` |
| `prais y x, corc` | `sp.prais(...)` |
| `reg3 (y1 = …) (y2 = …)` | `sp.three_sls(...)` |
| `logit`, `probit`, `tobit`, `heckman`, `truncreg` | `sp.logit`, `sp.probit`, `sp.tobit`, `sp.heckman`, `sp.truncreg` |

Each chapter script names the Stata command above every StatsPAI call.

Each chapter script is plain Python in
[jupytext](https://jupytext.readthedocs.io/) percent format. You can run it as
a script, open it in VS Code or Jupyter as a notebook, or read the executed
notebook in `notebooks/`.

---

## Books with a StatsPAI version

| Book | Chapters | Examples checked | Parity with Stata 18 | Code |
|---|---|---:|---|---|
| Wooldridge, *Introductory Econometrics: A Modern Approach*, 7th ed. | 2–18 | 350 | **345 ✅ · 4 ⚠️ · 1 ❌** | [`books/wooldridge-introductory-econometrics`](books/wooldridge-introductory-econometrics) |

Next in line: Stock & Watson, *Introduction to Econometrics*; Angrist & Pischke,
*Mostly Harmless Econometrics*; Cunningham, *Causal Inference: The Mixtape*;
Huntington-Klein, *The Effect*.

### Wooldridge, *Introductory Econometrics* (7e)

| Chapter | Python (StatsPAI) | Stata reference | Examples | Parity |
|---|---|---|---:|---|
| 2 The simple regression model | [`ch02`](books/wooldridge-introductory-econometrics/ch02_simple_regression.py) · [notebook](books/wooldridge-introductory-econometrics/notebooks/ch02_simple_regression.ipynb) | [`ch02.do`](books/wooldridge-introductory-econometrics/stata/ch02.do) | 10 | ✅ all |
| 3 Multiple regression | [`ch03`](books/wooldridge-introductory-econometrics/ch03_multiple_regression.py) | [`ch03.do`](books/wooldridge-introductory-econometrics/stata/ch03.do) | 12 | ✅ all |
| 4 Inference | [`ch04`](books/wooldridge-introductory-econometrics/ch04_inference.py) | [`ch04.do`](books/wooldridge-introductory-econometrics/stata/ch04.do) | 32 | 29 ✅ · 3 ⚠️ data |
| 5 OLS asymptotics | [`ch05`](books/wooldridge-introductory-econometrics/ch05_ols_asymptotics.py) | [`ch05.do`](books/wooldridge-introductory-econometrics/stata/ch05.do) | 6 | ✅ all |
| 6 Further issues | [`ch06`](books/wooldridge-introductory-econometrics/ch06_further_issues.py) | [`ch06.do`](books/wooldridge-introductory-econometrics/stata/ch06.do) | 29 | ✅ all |
| 7 Dummy variables | [`ch07`](books/wooldridge-introductory-econometrics/ch07_dummy_variables.py) | [`ch07.do`](books/wooldridge-introductory-econometrics/stata/ch07.do) | 25 | 24 ✅ · 1 ⚠️ data |
| 8 Heteroskedasticity | [`ch08`](books/wooldridge-introductory-econometrics/ch08_heteroskedasticity.py) | [`ch08.do`](books/wooldridge-introductory-econometrics/stata/ch08.do) | 26 | ✅ all |
| 9 Specification and data issues | [`ch09`](books/wooldridge-introductory-econometrics/ch09_specification.py) | [`ch09.do`](books/wooldridge-introductory-econometrics/stata/ch09.do) | 22 | ✅ all |
| 10 Basic time series regression | [`ch10`](books/wooldridge-introductory-econometrics/ch10_time_series.py) | [`ch10.do`](books/wooldridge-introductory-econometrics/stata/ch10.do) | 20 | ✅ all |
| 11 Further issues with time series | [`ch11`](books/wooldridge-introductory-econometrics/ch11_time_series_further.py) | [`ch11.do`](books/wooldridge-introductory-econometrics/stata/ch11.do) | 9 | ✅ all |
| 12 Serial correlation | [`ch12`](books/wooldridge-introductory-econometrics/ch12_serial_correlation.py) | [`ch12.do`](books/wooldridge-introductory-econometrics/stata/ch12.do) | 23 | ✅ all |
| 13 Pooled cross sections, simple panels | [`ch13`](books/wooldridge-introductory-econometrics/ch13_pooled_panel.py) | [`ch13.do`](books/wooldridge-introductory-econometrics/stata/ch13.do) | 23 | ✅ all |
| 14 Advanced panel methods | [`ch14`](books/wooldridge-introductory-econometrics/ch14_panel_methods.py) | [`ch14.do`](books/wooldridge-introductory-econometrics/stata/ch14.do) | 14 | ✅ all |
| 15 Instrumental variables and 2SLS | [`ch15`](books/wooldridge-introductory-econometrics/ch15_iv_2sls.py) | [`ch15.do`](books/wooldridge-introductory-econometrics/stata/ch15.do) | 24 | ✅ all |
| 16 Simultaneous equations | [`ch16`](books/wooldridge-introductory-econometrics/ch16_simultaneous_equations.py) | [`ch16.do`](books/wooldridge-introductory-econometrics/stata/ch16.do) | 11 | ✅ all |
| 17 Limited dependent variables | [`ch17`](books/wooldridge-introductory-econometrics/ch17_limited_dependent.py) | [`ch17.do`](books/wooldridge-introductory-econometrics/stata/ch17.do) | 36 | 35 ✅ · 1 ❌ |
| 18 Advanced time series topics | [`ch18`](books/wooldridge-introductory-econometrics/ch18_advanced_time_series.py) | [`ch18.do`](books/wooldridge-introductory-econometrics/stata/ch18.do) | 28 | ✅ all |

Full detail, example by example: [`parity/PARITY.md`](books/wooldridge-introductory-econometrics/parity/PARITY.md).

The 4 ⚠️ are caused by the data, not the estimator. The `wooldridge` Python
package rounds a few values differently from Stata's `bcuse` files. When you
run StatsPAI on the `bcuse` file, it matches Stata to 1e-13. The one ❌ is
`ex17_5` (Heckman two-step). The coefficients are identical, but StatsPAI
reports N = 428 (the selected sample), while Stata's `e(N)` is 753 (the
probit sample).

---

## The list

Econometrics textbooks with official or companion code. **Python version**
shows what exists in Python today. A link to this repo means a StatsPAI version
checked against Stata.

### Textbooks with Python code

| Book | Author(s) | Free online | Code | Python version |
|---|---|:-:|---|---|
| *Using Python for Introductory Econometrics* (companion to Wooldridge) | Heiss & Brunner | ✓ | [upfie.net](http://www.upfie.net/) | Official (statsmodels) · **[StatsPAI ✅](books/wooldridge-introductory-econometrics)** |
| *Causal Inference: The Mixtape* | Cunningham | ✓ | [mixtape.scunning.com](https://mixtape.scunning.com/) | Official (Python, R, Stata) · StatsPAI planned |
| *The Effect* | Huntington-Klein | ✓ | [theeffectbook.net](https://theeffectbook.net/) | Official (Python, R, Stata) · StatsPAI planned |
| *Causal Inference for the Brave and True* | Facure | ✓ | [python-causality-handbook](https://matheusfacure.github.io/python-causality-handbook/) | Official |
| *Applied Causal Inference Powered by ML and AI* | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | ✓ | [causalml-book.org](https://causalml-book.org/) | Official (Python, R) |
| *Causal Inference: What If* | Hernán & Robins | ✓ | [whatifbook](https://miguelhernan.org/whatifbook) | Companion (Python, R, Stata, SAS) |
| *Data Analysis for Business, Economics, and Policy* | Békés & Kézdi | — | [gabors-data-analysis.com](https://gabors-data-analysis.com/) | Official (Python, R, Stata) |
| *QuantEcon Lectures* | Sargent & Stachurski | ✓ | [python.quantecon.org](https://python.quantecon.org/) | Official |
| *Coding for Economists* | Turrell | ✓ | [coding-for-economists](https://aeturrell.github.io/coding-for-economists/) | Official |
| *Python for Econometrics, Statistics and Data Analysis* | Sheppard | ✓ | [kevinsheppard.com](https://www.kevinsheppard.com/teaching/python/notes/) | Official |
| *Mostly Harmless Econometrics* | Angrist & Pischke | — | [mostly-harmless-replication](https://github.com/vikjam/mostly-harmless-replication) | Community (Python, R, Stata) · StatsPAI planned |

### Textbooks with R code

| Book | Author(s) | Free online | Code | Python version |
|---|---|:-:|---|---|
| *Using R for Introductory Econometrics* (companion to Wooldridge) | Heiss | ✓ | [urfie.net](http://www.urfie.net/) | **[StatsPAI ✅](books/wooldridge-introductory-econometrics)** |
| *Introduction to Econometrics with R* (companion to Stock & Watson) | Hanck, Arnold, Gerber, Schmelzer | ✓ | [econometrics-with-r.org](https://www.econometrics-with-r.org/) | StatsPAI planned |
| *Principles of Econometrics with R* (companion to Hill, Griffiths & Lim) | Colonescu | ✓ | [bookdown.org/ccolonescu/RPoE4](https://bookdown.org/ccolonescu/RPoE4/) | — |
| *Econometrics* | Hansen | ✓ | [ssc.wisc.edu/~bhansen](https://users.ssc.wisc.edu/~bhansen/econometrics/) | — (R, Stata, MATLAB) |

### Textbooks with Stata code

| Book | Author(s) | Free online | Code | Python version |
|---|---|:-:|---|---|
| *Introductory Econometrics: A Modern Approach* | Wooldridge | — | [Stata Press](https://www.stata.com/bookstore/introductory-econometrics/) · `ssc install bcuse` | **[StatsPAI ✅](books/wooldridge-introductory-econometrics)** |
| *Econometric Analysis of Cross Section and Panel Data* | Wooldridge | — | [Stata Press](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) | — |
| *Microeconometrics Using Stata* | Cameron & Trivedi | — | [Stata Press](https://www.stata.com/bookstore/microeconometrics-stata/) | — |
| *Using Stata for Principles of Econometrics* | Adkins & Hill | — | [Stata Press](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) | — |

---

## How parity is checked

Each book has three parts:

```
books/<book>/
├── chNN_<topic>.py        the Python version (StatsPAI)
├── stata/chNN.do          the same examples in Stata 18
└── parity/
    ├── stata_results/     what the do-files export (committed)
    └── PARITY.md          StatsPAI vs Stata, example by example
```

1. The do-files run every example in Stata and export each coefficient,
   standard error, N and test statistic with two small helpers
   ([`tools/stata`](tools/stata)).
2. [`tools/compare.py`](tools/compare.py) runs the Python scripts. It collects
   every result named after an example (`ex8_4`, `ex15_5_robust`, …) and
   compares it with the Stata export, term by term.
3. ✅ means the largest relative difference is ≤ 1e-4, which is the float
   storage limit of `.dta` data. ⚠️ means ≤ 1e-2, and ❌ means anything larger.
   A ⚠️ or ❌ always gets a written reason. The code is never tuned to force
   a match.

The Stata results are committed, so the [CI workflow](.github/workflows/parity.yml)
re-runs every book against the latest StatsPAI release on every push and every
week, without needing Stata. A StatsPAI release that changes a number breaks
the build.

---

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

The data come from the [`wooldridge`](https://pypi.org/project/wooldridge/)
package, which has the same files as Stata's `bcuse`.

---

## Contributing

You can contribute in two ways: add a book to the list, or write the StatsPAI
version of a book. [CONTRIBUTING.md](CONTRIBUTING.md) describes the folder
layout and naming rules. If StatsPAI gets a number wrong, please open an issue at
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI/issues) with a minimal
reproduction.

## License

[MIT](LICENSE). The textbooks belong to their authors and publishers. This
repo contains only original code and links.
