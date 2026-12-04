<p align="center"><b>English</b> · <a href="README.md">简体中文</a></p>

# Awesome Econometrics Books — with a Python version in StatsPAI

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

> ## 🔥 Featured · [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) — the Python drop-in replacement for Stata & R, built for AI agents
>
> - 🔁 **Replaces Stata / R**: one `import statspai as sp` covers what you reach for in `reghdfe`, `csdid`, `rdrobust`, `synth`, `fixest`, `did` — DID / RD / IV / SCM / DML / matching
> - 🤖 **Agent-native by design**: structured result objects plus a built-in MCP server, so Claude, Codex and other agents can call, diagnose, audit and tabulate directly
> - ⚡ **Faster**: no Stata / R session to spin up, no license — a pure-Python pipeline that runs faster end to end
> - 🏛️ **Maintained by the same team**: StatsPAI and this repo are built and maintained by the same team (Stanford REAP); the textbook replications here are how StatsPAI is checked against Stata
>
> 👉 **[github.com/brycewang-stanford/StatsPAI](https://github.com/brycewang-stanford/StatsPAI)** · `pip install statspai` · MIT licensed · ⭐ Star it

<div align="center">

  <table>
    <tr>
      <td align="center">
        <a href="https://github.com/brycewang-stanford/StatsPAI"><img src="images/statspai-logo.png" alt="StatsPAI" width="360" /></a>
      </td>
      <td width="72"></td>
      <td align="center">
        <img src="images/stanford-reap-logo.png" alt="Stanford REAP - Center on China's Economy & Institutions" width="440" />
      </td>
    </tr>
  </table>

  <strong>Stanford REAP × StatsPAI</strong> · An academic–industrial AI toolkit for empirical research<br/>
  <sub>Built by Stanford's empirical-methodology team — textbook examples redone in Python and checked against Stata</sub>

</div>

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
| Wooldridge, *Introductory Econometrics* (7e) | 2–18, every data example | **369 / 369 identical** | [books/wooldridge-introductory-econometrics](books/wooldridge-introductory-econometrics/) |
| Cunningham, *Causal Inference: The Mixtape* (2021) | 2–10, every do-file in the book's `Do/` folder (simulations shown, not compared) | **312 / 312 identical** | [books/causal-inference-mixtape](books/causal-inference-mixtape/) |
| Angrist, Pischke, *Mastering 'Metrics* (2014) | 1, 3–6, all of the authors' public Stata code and data | **425 / 427 identical**; the other 2 are a Stata precision problem | [books/mastering-metrics](books/mastering-metrics/) |
| Angrist, Pischke, *Mostly Harmless Econometrics* (2009) | 2–8, the tables and figures with public data (both MIT archives and the authors' do-files) | **1,376 / 1,379 identical**; the other 3 are quantile regressions with no unique solution | [books/mostly-harmless-econometrics](books/mostly-harmless-econometrics/) |
| Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD Designs* (2020, 2024) | *Foundations* §2–5 (both datasets) and *Extensions* §2–5: every snippet, table and figure of the authors' replication code | **288 / 365 identical**, 44 more permutation p-values within Monte Carlo error; the other 33 are all explained, 5 of them on Stata 18's side | [books/practical-introduction-rd](books/practical-introduction-rd/) |
| Hill, Griffiths, Lim, *Principles of Econometrics* 5e (2018) | 2–16, every example of Adkins & Hill's *Using Stata for POE5* (Monte Carlo included) | **1,022 / 1,039 identical**, 16 more within 1e-2; none of the 17 differences is a wrong StatsPAI number (8 are Stata's `arima`/`arch` stopping early) | [books/principles-of-econometrics](books/principles-of-econometrics/) |
| Cameron, Trivedi, *Microeconometrics Using Stata* 2e (2022) | 3–15 and 17–28, the authors' do-files (simulations on shared draws) | **864 / 908 identical**, 13 more within 1e-2; the 30 differences are all explained, some of them StatsPAI bugs (`panel_fgls`, `ivprobit` standard errors, `truncreg`) | [books/microeconometrics-using-stata](books/microeconometrics-using-stata/) |
| Hernán, Robins, *Causal Inference: What If* (2020) | Part II (Chapters 11–17), every program of Murray's Stata code (bootstraps included) | **427 / 430 identical**; 2 more within 1e-2; none of the 3 differences is a wrong StatsPAI number | [books/causal-inference-what-if](books/causal-inference-what-if/) |
| Stock, Watson, *Introduction to Econometrics* 4e (2019) | 2–7, 9–13 and 15, every chapter with the authors' replication code (Stata; RATS translated for Chapter 15) | **287 / 287 identical** | [books/stock-watson-introduction-to-econometrics](books/stock-watson-introduction-to-econometrics/) |
| Huntington-Klein, *The Effect* 2e (2025) | 4 and 13–21, every chapter with Stata code (simulations on shared draws) | **141 / 142 identical**; the other 1 is Stata's N with `iweight` | [books/the-effect](books/the-effect/) |
| Hansen, *Econometrics* (2022) | 3, 4, 8, 10–12, 14–18, 20, 23–26: every chapter with the author's Stata programs | **752 / 757 identical**, 4 more within 1e-2; none of the 5 differences is a wrong StatsPAI number | [books/hansen-econometrics](books/hansen-econometrics/) |
| Wooldridge, *Econometric Analysis of Cross Section and Panel Data* | 4–7, 9–11, 15–20: every example in UCLA OARC's Stata code (1st-edition numbering) | **121 / 122 identical**; the other is a constant that is zero by construction | [books/wooldridge-cross-section-panel](books/wooldridge-cross-section-panel/) |
| Doğan, Taşpınar, *Introduction to Econometrics with Python* (2026) | 11–28 (the website's numbering; Stock & Watson 1–18): all of the book's econometrics code, Monte Carlo and cross-validation included | **356 / 368 identical**, 9 more are Monte Carlo coverage rates within Monte Carlo error, and 3 differ by less than 1e-3; no wrong number from StatsPAI | [books/dogan-econometrics-with-python](books/dogan-econometrics-with-python/) |

Each edition has one Python script per chapter (also as an executed notebook),
the matching Stata do-file, and a parity report. "Identical" means
coefficients, standard errors, N and test statistics agree to a relative
1e-4 or better (mostly 1e-10). Every exception is listed with its cause. The
one open case in Wooldridge is Example 17.5 (Heckman two-step): the
coefficients are identical, but StatsPAI reports N = 428 (the selected sample)
while Stata reports 753 (the probit sample). StatsPAI issues found along the
way are collected in [StatsPAI问题汇总-Wooldridge-Mixtape-done.md](StatsPAI-problems/StatsPAI问题汇总-Wooldridge-Mixtape-done.md),
[StatsPAI问题汇总-mastering-metrics-done.md](StatsPAI-problems/StatsPAI问题汇总-mastering-metrics-done.md),
[StatsPAI问题汇总-mostly-harmless-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-mostly-harmless-econometrics-done.md),
[StatsPAI问题汇总-practical-introduction-rd-done.md](StatsPAI-problems/StatsPAI问题汇总-practical-introduction-rd-done.md),
[StatsPAI问题汇总-principles-of-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-principles-of-econometrics-done.md),
[StatsPAI问题汇总-microeconometrics-using-stata-done.md](StatsPAI-problems/StatsPAI问题汇总-microeconometrics-using-stata-done.md),
[StatsPAI问题汇总-causal-inference-what-if-done.md](StatsPAI-problems/StatsPAI问题汇总-causal-inference-what-if-done.md),
[StatsPAI问题汇总-stock-watson-done.md](StatsPAI-problems/StatsPAI问题汇总-stock-watson-done.md),
[StatsPAI问题汇总-the-effect-done.md](StatsPAI-problems/StatsPAI问题汇总-the-effect-done.md),
[StatsPAI问题汇总-hansen-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-hansen-econometrics-done.md),
[StatsPAI问题汇总-wooldridge-cross-section-panel-done.md](StatsPAI-problems/StatsPAI问题汇总-wooldridge-cross-section-panel-done.md) and
[StatsPAI问题汇总-dogan-econometrics-with-python.md](StatsPAI-problems/StatsPAI问题汇总-dogan-econometrics-with-python.md) (in Chinese).

## Priority list: books translated into StatsPAI

All ten books on this list are done. Each has code and data released by its
authors or publisher, and each StatsPAI edition is checked against Stata
example by example.

| # | Book | Official code | Data | Main methods |
|:-:|---|---|---|---|
| 1 | Angrist, Pischke, *Mastering 'Metrics* (2014) ✅ [done](books/mastering-metrics/) | 📊 [one do-file bundle per table](https://www.masteringmetrics.com/resources/) | [all data](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | Randomized trials, regression, IV, RD, DiD |
| 2 | Angrist, Pischke, *Mostly Harmless Econometrics* (2009) ✅ [done](books/mostly-harmless-econometrics/) | 📊 [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive) · 🐍📘📊 [community](https://github.com/vikjam/mostly-harmless-replication) | with the code (.dta) | Matching, 2SLS, robust and clustered SEs, RD, DiD |
| 3 | Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD* (2020, 2024) ✅ [done](books/practical-introduction-rd/) | 🐍📘📊 [Foundations](https://github.com/rdpackages-replication/CIT_2020_CUP) · [Extensions](https://github.com/rdpackages-replication/CIT_2024_CUP) | with the code (.dta / .csv) | rdrobust, rddensity, rdplot, local randomization |
| 4 | Hill, Griffiths, Lim, *Principles of Econometrics* 5e (Adkins, Hill, *Using Stata for POE5*) ✅ [done](books/principles-of-econometrics/) | 📊 [all do-files](https://www.stata.com/texts/s4poe5/s4poe5_dofiles.zip) | [all Stata data](https://www.stata.com/texts/s4poe5/s4poe5_statadata.zip) | OLS, ARCH/GARCH, VAR/VEC, unit roots, panel, limited dependent variables |
| 5 | Cameron, Trivedi, *Microeconometrics Using Stata* 2e (2022) ✅ [done](books/microeconometrics-using-stata/) | 📊 [mus2.zip](https://www.stata-press.com/data/mus2/mus2.zip) (do-files and data) | with the code | Count models, quantile regression, nonlinear panel, GMM, bootstrap, lasso |
| 6 | Hernán, Robins, *Causal Inference: What If* (2020) ✅ [done](books/causal-inference-what-if/) | 📊 [Stata](https://miguelhernan.org/s/stata_part2.zip) · 📘 [R](https://miguelhernan.org/s/Rcode_WhatIf_part2.zip) · 🐍 [Python](https://github.com/jrfiedler/causal_inference_python_code) · 📘📊 [Murray](https://remlapmot.github.io/cibookex-r/) | [nhefs.dta](https://miguelhernan.org/s/nhefs.dta) | IPW, g-formula, propensity scores, IV, g-estimation, survival |
| 7 | Stock, Watson, *Introduction to Econometrics* 4e (2019) ✅ [done](books/stock-watson-introduction-to-econometrics/) | 📊 [replication files](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) · 📘 [*Econometrics with R*](https://www.econometrics-with-r.org/) | same page | HAC SEs, panel, IV, time series |
| 8 | Huntington-Klein, *The Effect* 2e (2025) ✅ [done](books/the-effect/) | 🐍📘📊 inside [each chapter](https://theeffectbook.net/) | [causaldata](https://github.com/NickCH-K/causaldata) | Matching, DiD, event study, fixed effects, synthetic control |
| 9 | Hansen, *Econometrics* (2022) ✅ [done](books/hansen-econometrics/) | 📘📊 + MATLAB [all programs](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip) | [all data](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | GMM, bootstrap, nonparametrics, threshold models |
| 10 | Wooldridge, *Econometric Analysis of Cross Section and Panel Data* 2e (2010) ✅ [done](books/wooldridge-cross-section-panel/) | 📊 [UCLA OARC examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/) (some chapters) | [Stata data](https://www.stata.com/texts/eacsap/) | Graduate companion to Wooldridge's introductory book |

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
- [Waiting list](#waiting-list)

## Introductory and general econometrics

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | data: [Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) | | [✅ 7e](books/wooldridge-introductory-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | 🐍 [code](https://github.com/danielbr2/U.FIE) | 🆓 | |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | 📘 | 🆓 | |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) (companion to Stock & Watson) | Hanck, Arnold, Gerber, Schmelzer | 📘 [code](https://github.com/mca91/EconometricsWithR) | 🆓 | |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | 📊 [replication files and data](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) | | [✅](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) (companion to Stock & Watson, 2026) | Doğan, Taşpınar | 🐍 [data](https://github.com/osmdogan/datasets) | 🆓 | [✅](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | 📘📊 supplements | | [✅](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) (for POE 4e) | Colonescu | 📘 [data](https://github.com/ccolonescu/PoEdata) | 🆓 | |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | 📊 [files](https://www.stata.com/texts/s4poe5/) | | |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | 📘📊 + MATLAB [programs](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [data](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | | [✅](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | 📘 | | |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | 📘 [AER](https://cran.r-project.org/package=AER) | | |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | 📊 [data](https://www.stata-press.com/data/imeus2.html) | | |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | 🐍📘📊 [code](https://github.com/gabors-data-analysis/da_case_studies) | | |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | 🐍📘 + Excel | 🆓 | |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | 📘 [site](https://sites.google.com/view/microeconometricswithr/) | | |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata ed. 2021) | Imai | 📘📊 | | |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (*Econometrics and Stata Applications*, in Chinese, 2e, 2024) | Chen Qiang | 📊 [data and programs](http://www.econometrics-stata.com/col.jsp?id=101) | | |

## Causal inference and program evaluation

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Causal Inference: The Mixtape*](https://mixtape.scunning.com/) (2021; 2nd ed. *The Remix*, 2026) | Cunningham | 🐍📘📊 [code](https://github.com/scunning1975/mixtape) | 🆓 | [✅](books/causal-inference-mixtape/) |
| [*The Effect*](https://theeffectbook.net/) (2e, 2025) | Huntington-Klein | 🐍📘📊 [data](https://github.com/NickCH-K/causaldata) | 🆓 | [✅](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | 🐍 [code](https://github.com/matheusfacure/python-causality-handbook) | 🆓 | |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | 🐍 [code](https://github.com/matheusfacure/causal-inference-in-python-code) | | |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | 📊 [official](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), 🐍📘📊 [community](https://github.com/vikjam/mostly-harmless-replication) |  | [✅](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | 📊 [do-files](https://www.masteringmetrics.com/resources/), [data](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | | [✅](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | 🐍📘📊 + SAS [code and data](https://miguelhernan.org/whatifbook) | 🆓 | [✅](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | 🐍📘📊 code: [2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | 🆓 | [✅](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | 🐍📘 [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | 🆓 | |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | 📘 [code](https://github.com/r-causal/causal-inference-in-R) | 🆓 | |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | 📘 [code and data](https://doi.org/10.7910/DVN/ZX3VEV) | 🆓 | |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (due December 2026) | de Chaisemartin, D'Haultfœuille | 📘📊 `ssc install cc_xd_didtextbook` | | |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | 🐍📘 [code](https://github.com/jeremylhour/ml4econometrics) | | |

## Microeconometrics and panel data

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 2 vols) | Cameron, Trivedi | 📊 [do-files and data](https://www.stata-press.com/data/mus2.html) | | [✅](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | 📊 [data](https://www.stata.com/texts/eacsap/), [UCLA examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/) | | [✅](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | 📊 [programs](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) | | |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | 📘 [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) | | |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | 📊 SPost13 | | |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | 📊 [data](https://www.stata-press.com/data/mlmus4.html) | | |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | 📊 [data](https://www.stata-press.com/data/ivrm2.html) | | |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | 🐍📘📊 [code and data](https://www.damianclarke.net/books/microeconometrics/) | | |
| *Microeconometrics with R* (2025) | Croissant | 📘 [micsr](https://cran.r-project.org/package=micsr), [book source](https://github.com/ycroissant/micsr_book) | | |

## Time series and forecasting

| Book | Authors | Code | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | 📘 [fpp3](https://github.com/robjhyndman/fpp3) · 🐍 | 🆓 | |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | 📘 [astsa](https://github.com/nickpoison/astsa) | | |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | 📊 [data](https://www.stata-press.com/data/itsus1r.html) | | |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | 📘 | | |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | 🐍📘 + MATLAB [code and data](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) | | |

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

## Waiting list

No publicly downloadable code has been found for these books yet (checked
October 2026). They move to the list above once it is. If you know a link,
please open an issue or a pull request.

| Book (in Chinese) | Authors | Published | Status |
|---|---|---|---|
| 《计量经济学》 *Econometrics* (6e) | Li Zinai, Pan Wenqing | Higher Education Press, 2024 | No public download page found |
| 《基于设计的计量经济学》 *Design-Based Econometrics* (2e) | Zhao Xiliang | Peking University Press, 2026 | No public download page found |
| 《因果推断计量经济学》 *Causal Inference Econometrics* | Xu Xiaojun, Lan Jiajun | Tsinghua University Press, 2025 | Teaching materials mentioned, no code |
| 《计量经济学》 *Econometrics* (8e) | Pan Shengchu, Zhou Lingyao | China Renmin University Press, 2025 | Uses EViews; no public download page found |
| 《计量经济学：使用 Python》 *Econometrics with Python* | Zhu Shunquan, Yang Bingduo | China Machine Press, 2025 | Python code and data for instructors only |
| 《因果推断导论》 *Causal Inference* (Chinese translation) | Imbens, Rubin | Truth & Wisdom Press, 2025 | No companion code found |
| 《微观计量经济学》 *Microeconometrics* | Jin Jiang | Peking University Press, 2024 | No public download page found |
| 《宏观计量经济学》 *Macroeconometrics* | Zheng Tingguo | Peking University Press, 2026 | No public download page found |
| 《空间计量经济学：理论与 Stata 应用》 *Spatial Econometrics: Theory and Stata Applications* | Jiang Lei | Fudan University Press, 2026 | No public download page found |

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
git clone https://github.com/brycewang-stanford/awesome-econometric-books-with-code.git
cd awesome-econometric-books-with-code
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Python ≥ 3.10

# run one chapter
.venv/bin/python books/wooldridge-introductory-econometrics/ch15_iv_2sls.py

# re-check a whole book against Stata
.venv/bin/python tools/compare.py books/wooldridge-introductory-econometrics

# build the notebooks
.venv/bin/python tools/build_notebooks.py books/wooldridge-introductory-econometrics

# download a book's own code into its original/ folder (no argument: every book)
.venv/bin/python tools/fetch_original.py books/causal-inference-what-if
```

## Repository layout

```text
books/<book>/
├── README.md          chapter index, Stata → StatsPAI command map, known differences
├── chNN_<topic>.py    one StatsPAI script per chapter (jupytext percent format)
├── notebooks/         the same scripts, executed
├── stata/chNN.do      the reference run in Stata
├── original/          the book's own code (downloaded by fetch_original.py; copyright stays with its authors)
└── parity/            Stata's exported numbers and PARITY.md
tools/
├── compare.py         StatsPAI vs Stata, example by example
├── build_notebooks.py scripts → executed notebooks
├── fetch_original.py  downloads each book's own code into original/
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

---

<div align="center">

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/brycewang-stanford/StatsPAI"><img src="images/statspai-logo.png" alt="StatsPAI" width="260" /></a>
    </td>
    <td width="40"></td>
    <td align="center">
      <img src="images/stanford-reap-logo.png" alt="Stanford REAP" width="320" />
    </td>
  </tr>
</table>

<sub><strong>Stanford REAP × StatsPAI</strong> · An academic–industrial AI toolkit for empirical research</sub>

</div>

<!-- BEGIN statspai-ecosystem (generated from brycewang-stanford/ecosystem.json) -->

## StatsPAI ecosystem

- **Library.** [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (causal inference and econometrics in Python, checked against R and Stata)
- **Tools and evidence.** [stata-code](https://github.com/brycewang-stanford/stata-code) (lets coding agents, Jupyter and VS Code drive Stata) · [statspai-book](https://github.com/brycewang-stanford/statspai-book) (online book, in progress) · [awesome-econometric-books-with-code](https://github.com/brycewang-stanford/awesome-econometric-books-with-code) (twelve textbooks redone in Python, checked against Stata) · [p-hacking-skills](https://github.com/brycewang-stanford/p-hacking-skills) (measures specification search by coding agents)
- **Skills and workflows.** [Auto-Empirical-Research-Skills](https://github.com/brycewang-stanford/Auto-Empirical-Research-Skills) (agent skills for empirical research) · [Awesome-Journal-Skills](https://github.com/brycewang-stanford/Awesome-Journal-Skills) (journal-specific skill packs) · [Free-Research-Crew](https://github.com/brycewang-stanford/Free-Research-Crew) (a crew of RA agents, you stay the PI) · [Paper-WorkFlow](https://github.com/brycewang-stanford/Paper-WorkFlow) (staged workflow from idea to draft)

<!-- END statspai-ecosystem -->
