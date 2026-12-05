<p align="center"><b>English</b> · <a href="README.md">简体中文</a></p>

# Econometrics Textbooks with Code: Replications in StatsPAI, Checked against Stata

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

<div align="center">

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/brycewang-stanford/StatsPAI"><img src="images/statspai-logo.png" alt="StatsPAI" width="320" /></a>
    </td>
    <td width="56"></td>
    <td align="center">
      <img src="images/stanford-reap-logo.png" alt="Stanford REAP - Center on China's Economy & Institutions" width="400" />
    </td>
  </tr>
</table>

<sub><strong>Stanford REAP × StatsPAI</strong> · developed and maintained by the Stanford REAP team</sub>

</div>

This repository has two parts. The first is a curated list of
econometrics textbooks that come with code in **Python, R or Stata**. The
second is a Python replication of 49 of these books: the examples of
each book are recomputed with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and compared with
the output of Stata 18 number by number — coefficients, standard errors, test
statistics and the sample size N.

<p align="center"><a href="#the-books"><img src="images/covers-wall.jpg" alt="Covers of the 49 books replicated here" width="760"></a></p>
<p align="center"><sub>The 49 books replicated here. Click the image for the covers with links to each book.</sub></p>

Econometrics is taught mostly in Stata and R. The question examined here is
whether a textbook worked through in Python from start to finish yields the
same numerical results as the original. Of the 13,931 results compared
in the 49 books checked so far,
13,429 (96.4%) agree with Stata to a relative difference of
10⁻⁴ or less; counting results within 10⁻² and simulated results that agree
within Monte Carlo error, the share is 98.6%. The cause of each of
the remaining 191 differences is documented; the [roadmap](#roadmap) sets out
how to remove them.

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge Example 15.1. Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

## Contents

- [The books](#the-books)
- [Replication results](#replication-results)
- [Roadmap](#roadmap)
- [StatsPAI](#statspai)
- [How parity is checked](#how-parity-is-checked)
- [The list](#the-list)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [Citation](#citation)

## The books

All 49 books replicated here, in the order of the
[replication results](#replication-results); click a cover to open the book's
replication. Four online books have no printed cover and are shown with a
title card: Colonescu's *Principles of Econometrics with R*, Barrett et al.'s
*Causal Inference in R*, Facure's *Causal Inference for the Brave and True* and
Turrell's *Coding for Economists* (the last two cards carry the banner from the
book's website).

<table>
  <tr>
    <td align="center"><a href="books/wooldridge-introductory-econometrics/"><img src="images/covers/wooldridge-introductory-econometrics.jpg" alt="Introductory Econometrics: A Modern Approach" title="Introductory Econometrics: A Modern Approach" width="88" height="117"></a></td>
    <td align="center"><a href="books/heiss-using-python-intro-econometrics/"><img src="images/covers/heiss-using-python-intro-econometrics.jpg" alt="Using Python for Introductory Econometrics" title="Using Python for Introductory Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/heiss-using-r-intro-econometrics/"><img src="images/covers/heiss-using-r-intro-econometrics.jpg" alt="Using R for Introductory Econometrics" title="Using R for Introductory Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/hanck-econometrics-with-r/"><img src="images/covers/hanck-econometrics-with-r.jpg" alt="Introduction to Econometrics with R" title="Introduction to Econometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/stock-watson-introduction-to-econometrics/"><img src="images/covers/stock-watson-introduction-to-econometrics.jpg" alt="Introduction to Econometrics" title="Introduction to Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/dogan-econometrics-with-python/"><img src="images/covers/dogan-econometrics-with-python.jpg" alt="Introduction to Econometrics with Python" title="Introduction to Econometrics with Python" width="88" height="117"></a></td>
    <td align="center"><a href="books/principles-of-econometrics/"><img src="images/covers/principles-of-econometrics.jpg" alt="Principles of Econometrics" title="Principles of Econometrics" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/colonescu-poe-with-r/"><img src="images/covers/colonescu-poe-with-r.jpg" alt="Principles of Econometrics with R" title="Principles of Econometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/hansen-econometrics/"><img src="images/covers/hansen-econometrics.jpg" alt="Econometrics" title="Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/hansen-probability-statistics/"><img src="images/covers/hansen-probability-statistics.jpg" alt="Probability and Statistics for Economists" title="Probability and Statistics for Economists" width="88" height="117"></a></td>
    <td align="center"><a href="books/kleiber-zeileis-applied-econometrics-with-r/"><img src="images/covers/kleiber-zeileis-applied-econometrics-with-r.jpg" alt="Applied Econometrics with R" title="Applied Econometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/baum-modern-econometrics-stata/"><img src="images/covers/baum-modern-econometrics-stata.jpg" alt="An Introduction to Modern Econometrics Using Stata" title="An Introduction to Modern Econometrics Using Stata" width="88" height="117"></a></td>
    <td align="center"><a href="books/bekes-kezdi-data-analysis/"><img src="images/covers/bekes-kezdi-data-analysis.jpg" alt="Data Analysis for Business, Economics, and Policy" title="Data Analysis for Business, Economics, and Policy" width="88" height="117"></a></td>
    <td align="center"><a href="books/core-doing-economics/"><img src="images/covers/core-doing-economics.jpg" alt="Doing Economics" title="Doing Economics" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/adams-learning-microeconometrics-r/"><img src="images/covers/adams-learning-microeconometrics-r.jpg" alt="Learning Microeconometrics with R" title="Learning Microeconometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/imai-quantitative-social-science/"><img src="images/covers/imai-quantitative-social-science.jpg" alt="Quantitative Social Science" title="Quantitative Social Science" width="88" height="117"></a></td>
    <td align="center"><a href="books/chen-econometrics-stata/"><img src="images/covers/chen-econometrics-stata.jpg" alt="计量经济学及 Stata 应用" title="计量经济学及 Stata 应用" width="88" height="117"></a></td>
    <td align="center"><a href="books/causal-inference-mixtape/"><img src="images/covers/causal-inference-mixtape.jpg" alt="Causal Inference: The Mixtape" title="Causal Inference: The Mixtape" width="88" height="117"></a></td>
    <td align="center"><a href="books/the-effect/"><img src="images/covers/the-effect.jpg" alt="The Effect" title="The Effect" width="88" height="117"></a></td>
    <td align="center"><a href="books/facure-brave-and-true/"><img src="images/covers/facure-brave-and-true.jpg" alt="Causal Inference for the Brave and True" title="Causal Inference for the Brave and True" width="88" height="117"></a></td>
    <td align="center"><a href="books/facure-causal-inference-in-python/"><img src="images/covers/facure-causal-inference-in-python.jpg" alt="Causal Inference in Python" title="Causal Inference in Python" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/mostly-harmless-econometrics/"><img src="images/covers/mostly-harmless-econometrics.jpg" alt="Mostly Harmless Econometrics" title="Mostly Harmless Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/mastering-metrics/"><img src="images/covers/mastering-metrics.jpg" alt="Mastering 'Metrics" title="Mastering 'Metrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/causal-inference-what-if/"><img src="images/covers/causal-inference-what-if.jpg" alt="Causal Inference: What If" title="Causal Inference: What If" width="88" height="117"></a></td>
    <td align="center"><a href="books/practical-introduction-rd/"><img src="images/covers/practical-introduction-rd.jpg" alt="A Practical Introduction to Regression Discontinuity Designs" title="A Practical Introduction to Regression Discontinuity Designs" width="88" height="117"></a></td>
    <td align="center"><a href="books/causalml-book/"><img src="images/covers/causalml-book.jpg" alt="Applied Causal Inference Powered by ML and AI" title="Applied Causal Inference Powered by ML and AI" width="88" height="117"></a></td>
    <td align="center"><a href="books/barrett-causal-inference-in-r/"><img src="images/covers/barrett-causal-inference-in-r.jpg" alt="Causal Inference in R" title="Causal Inference in R" width="88" height="117"></a></td>
    <td align="center"><a href="books/ding-first-course-causal-inference/"><img src="images/covers/ding-first-course-causal-inference.jpg" alt="A First Course in Causal Inference" title="A First Course in Causal Inference" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/de-chaisemartin-dhaultfoeuille-did/"><img src="images/covers/de-chaisemartin-dhaultfoeuille-did.jpg" alt="Causal Inference with Differences-in-Differences" title="Causal Inference with Differences-in-Differences" width="88" height="117"></a></td>
    <td align="center"><a href="books/gaillac-lhour-ml-econometrics/"><img src="images/covers/gaillac-lhour-ml-econometrics.jpg" alt="Machine Learning for Econometrics" title="Machine Learning for Econometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/microeconometrics-using-stata/"><img src="images/covers/microeconometrics-using-stata.jpg" alt="Microeconometrics Using Stata" title="Microeconometrics Using Stata" width="88" height="117"></a></td>
    <td align="center"><a href="books/wooldridge-cross-section-panel/"><img src="images/covers/wooldridge-cross-section-panel.jpg" alt="Econometric Analysis of Cross Section and Panel Data" title="Econometric Analysis of Cross Section and Panel Data" width="88" height="117"></a></td>
    <td align="center"><a href="books/cameron-trivedi-microeconometrics-mma/"><img src="images/covers/cameron-trivedi-microeconometrics-mma.jpg" alt="Microeconometrics: Methods and Applications" title="Microeconometrics: Methods and Applications" width="88" height="117"></a></td>
    <td align="center"><a href="books/croissant-millo-panel-data-r/"><img src="images/covers/croissant-millo-panel-data-r.jpg" alt="Panel Data Econometrics with R" title="Panel Data Econometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/long-freese-categorical-dependent-variables/"><img src="images/covers/long-freese-categorical-dependent-variables.jpg" alt="Regression Models for Categorical Dependent Variables Using Stata" title="Regression Models for Categorical Dependent Variables Using Stata" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/rabe-hesketh-skrondal-multilevel/"><img src="images/covers/rabe-hesketh-skrondal-multilevel.jpg" alt="Multilevel and Longitudinal Modeling Using Stata" title="Multilevel and Longitudinal Modeling Using Stata" width="88" height="117"></a></td>
    <td align="center"><a href="books/mitchell-interpreting-regression-models/"><img src="images/covers/mitchell-interpreting-regression-models.jpg" alt="Interpreting and Visualizing Regression Models Using Stata" title="Interpreting and Visualizing Regression Models Using Stata" width="88" height="117"></a></td>
    <td align="center"><a href="books/clarke-applied-microeconometrics/"><img src="images/covers/clarke-applied-microeconometrics.jpg" alt="Applied Microeconometrics" title="Applied Microeconometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/croissant-microeconometrics-with-r/"><img src="images/covers/croissant-microeconometrics-with-r.jpg" alt="Microeconometrics with R" title="Microeconometrics with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/hyndman-fpp-pythonic/"><img src="images/covers/hyndman-fpp-pythonic.jpg" alt="Forecasting: Principles and Practice, the Pythonic Way" title="Forecasting: Principles and Practice, the Pythonic Way" width="88" height="117"></a></td>
    <td align="center"><a href="books/shumway-stoffer-time-series/"><img src="images/covers/shumway-stoffer-time-series.jpg" alt="Time Series Analysis and Its Applications" title="Time Series Analysis and Its Applications" width="88" height="117"></a></td>
    <td align="center"><a href="books/becketti-time-series-stata/"><img src="images/covers/becketti-time-series-stata.jpg" alt="Introduction to Time Series Using Stata" title="Introduction to Time Series Using Stata" width="88" height="117"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="books/paccagnini-macroeconometrics/"><img src="images/covers/paccagnini-macroeconometrics.jpg" alt="Macroeconometrics" title="Macroeconometrics" width="88" height="117"></a></td>
    <td align="center"><a href="books/brooks-econometrics-for-finance/"><img src="images/covers/brooks-econometrics-for-finance.jpg" alt="Introductory Econometrics for Finance" title="Introductory Econometrics for Finance" width="88" height="117"></a></td>
    <td align="center"><a href="books/ruppert-matteson-sdafe/"><img src="images/covers/ruppert-matteson-sdafe.jpg" alt="Statistics and Data Analysis for Financial Engineering" title="Statistics and Data Analysis for Financial Engineering" width="88" height="117"></a></td>
    <td align="center"><a href="books/tsay-financial-data-r/"><img src="images/covers/tsay-financial-data-r.jpg" alt="An Introduction to Analysis of Financial Data with R" title="An Introduction to Analysis of Financial Data with R" width="88" height="117"></a></td>
    <td align="center"><a href="books/turrell-coding-for-economists/"><img src="images/covers/turrell-coding-for-economists.jpg" alt="Coding for Economists" title="Coding for Economists" width="88" height="117"></a></td>
    <td align="center"><a href="books/islp-statistical-learning/"><img src="images/covers/islp-statistical-learning.jpg" alt="An Introduction to Statistical Learning with Applications in Python" title="An Introduction to Statistical Learning with Applications in Python" width="88" height="117"></a></td>
    <td align="center"><a href="books/rey-geographic-data-science/"><img src="images/covers/rey-geographic-data-science.jpg" alt="Geographic Data Science with Python" title="Geographic Data Science with Python" width="88" height="117"></a></td>
  </tr>
</table>

## Replication results

The table reports, book by book, the comparison with Stata 18. The columns are:

- **Identical**: largest relative difference at most 10⁻⁴, the float storage limit of `.dta` data (most results agree to 10⁻¹⁰);
- **Close**: largest relative difference at most 10⁻²;
- **Differ**: largest relative difference above 10⁻²;
- **Monte Carlo**: both sides are simulated (for example a permutation p-value) and agree within three Monte Carlo standard errors.

A difference does not mean that StatsPAI is wrong. Common causes are Stata's
optimizer stopping early at its default tolerance (`arima`, `arch`, `synth`),
estimators without a unique solution (quantile regression, synthetic-control
weights) and errors in StatsPAI itself. The cause of each one is given in the
book's `parity/PARITY.md`. The StatsPAI issues found along the way are
collected book by book (in Chinese) in [`StatsPAI-problems/`](StatsPAI-problems/).

| Book | Compared | Identical | Close | Differ | Monte Carlo |
|---|--:|--:|--:|--:|--:|
| ***Introductory and general econometrics*** | | | | | |
| [Wooldridge, *Introductory Econometrics: A Modern Approach*, 7th ed. (2020)](books/wooldridge-introductory-econometrics/) | 369 | 369 | 0 | 0 | – |
| [Heiss and Brunner, *Using Python for Introductory Econometrics*, 2nd ed. (2024)](books/heiss-using-python-intro-econometrics/) | 285 | 285 | 0 | 0 | – |
| [Heiss, *Using R for Introductory Econometrics*, 2nd ed. (2020)](books/heiss-using-r-intro-econometrics/) | 270 | 270 | 0 | 0 | – |
| [Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*](books/hanck-econometrics-with-r/) | 291 | 288 | 1 | 0 | 2 |
| [Stock and Watson, *Introduction to Econometrics*, 4th ed. (2019)](books/stock-watson-introduction-to-econometrics/) | 287 | 287 | 0 | 0 | – |
| [Doğan and Taşpınar, *Introduction to Econometrics with Python* (2026)](books/dogan-econometrics-with-python/) | 368 | 356 | 3 | 0 | 9 |
| [Hill, Griffiths and Lim, *Principles of Econometrics*, 5th ed. (2018)](books/principles-of-econometrics/) | 1,039 | 1,022 | 16 | 1 | – |
| [Colonescu, *Principles of Econometrics with R*](books/colonescu-poe-with-r/) | 228 | 226 | 2 | 0 | – |
| [Hansen, *Econometrics* (2022)](books/hansen-econometrics/) | 757 | 752 | 4 | 1 | – |
| [Hansen, *Probability and Statistics for Economists* (2022)](books/hansen-probability-statistics/) | 58 | 58 | 0 | 0 | – |
| [Kleiber and Zeileis, *Applied Econometrics with R* (2008)](books/kleiber-zeileis-applied-econometrics-with-r/) | 141 | 139 | 2 | 0 | – |
| [Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd ed. (2026)](books/baum-modern-econometrics-stata/) | 366 | 357 | 2 | 7 | – |
| [Békés and Kézdi, *Data Analysis for Business, Economics, and Policy* (2021)](books/bekes-kezdi-data-analysis/) | 393 | 385 | 3 | 5 | – |
| [CORE Econ, *Doing Economics*](books/core-doing-economics/) | 105 | 104 | 0 | 1 | – |
| [Adams, *Learning Microeconometrics with R* (2021)](books/adams-learning-microeconometrics-r/) | 138 | 136 | 2 | 0 | – |
| [Imai, *Quantitative Social Science* (2017)](books/imai-quantitative-social-science/) | 183 | 182 | 1 | 0 | – |
| [Chen, *Econometrics and Stata Applications* (in Chinese), 2nd ed. (2024)](books/chen-econometrics-stata/) | 326 | 299 | 9 | 18 | – |
| ***Causal inference and program evaluation*** | | | | | |
| [Cunningham, *Causal Inference: The Mixtape* (2021)](books/causal-inference-mixtape/) | 312 | 312 | 0 | 0 | – |
| [Huntington-Klein, *The Effect*, 2nd ed. (2025)](books/the-effect/) | 142 | 141 | 0 | 1 | – |
| [Facure, *Causal Inference for the Brave and True*](books/facure-brave-and-true/) | 204 | 200 | 4 | 0 | – |
| [Facure, *Causal Inference in Python* (2023)](books/facure-causal-inference-in-python/) | 151 | 150 | 1 | 0 | – |
| [Angrist and Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | 1,379 | 1,376 | 2 | 1 | – |
| [Angrist and Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | 427 | 425 | 2 | 0 | – |
| [Hernán and Robins, *Causal Inference: What If* (2020)](books/causal-inference-what-if/) | 430 | 427 | 2 | 1 | – |
| [Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression Discontinuity Designs* (2020, 2024)](books/practical-introduction-rd/) | 365 | 288 | 14 | 19 | 44 |
| [Chernozhukov, Hansen, Kallus, Spindler and Syrgkanis, *Applied Causal Inference Powered by ML and AI* (2024)](books/causalml-book/) | 121 | 100 | 16 | 5 | – |
| [Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*](books/barrett-causal-inference-in-r/) | 146 | 139 | 2 | 5 | – |
| [Ding, *A First Course in Causal Inference* (2024)](books/ding-first-course-causal-inference/) | 181 | 145 | 3 | 0 | 33 |
| [de Chaisemartin and D'Haultfœuille, *Causal Inference with Differences-in-Differences* (2026)](books/de-chaisemartin-dhaultfoeuille-did/) | 93 | 75 | 5 | 9 | 4 |
| [Gaillac and L'Hour, *Machine Learning for Econometrics* (2025)](books/gaillac-lhour-ml-econometrics/) | 62 | 56 | 1 | 5 | – |
| ***Microeconometrics and panel data*** | | | | | |
| [Cameron and Trivedi, *Microeconometrics Using Stata*, 2nd ed. (2022)](books/microeconometrics-using-stata/) | 908 | 864 | 13 | 30 | 1 |
| [Wooldridge, *Econometric Analysis of Cross Section and Panel Data* (2010)](books/wooldridge-cross-section-panel/) | 122 | 121 | 0 | 1 | – |
| [Cameron and Trivedi, *Microeconometrics: Methods and Applications* (2005)](books/cameron-trivedi-microeconometrics-mma/) | 508 | 497 | 9 | 2 | – |
| [Croissant and Millo, *Panel Data Econometrics with R* (2018)](books/croissant-millo-panel-data-r/) | 129 | 124 | 1 | 4 | – |
| [Long and Freese, *Regression Models for Categorical Dependent Variables Using Stata*, 3rd ed. (2014)](books/long-freese-categorical-dependent-variables/) | 405 | 388 | 7 | 10 | – |
| [Rabe-Hesketh and Skrondal, *Multilevel and Longitudinal Modeling Using Stata*, 4th ed. (2022)](books/rabe-hesketh-skrondal-multilevel/) | 194 | 171 | 15 | 8 | – |
| [Mitchell, *Interpreting and Visualizing Regression Models Using Stata*, 2nd ed. (2021)](books/mitchell-interpreting-regression-models/) | 224 | 219 | 4 | 1 | – |
| [Clarke, *Applied Microeconometrics* (2026)](books/clarke-applied-microeconometrics/) | 223 | 174 | 5 | 19 | 25 |
| [Croissant, *Microeconometrics with R* (2025)](books/croissant-microeconometrics-with-r/) | 293 | 285 | 8 | 0 | – |
| ***Time series and forecasting*** | | | | | |
| [Hyndman et al., *Forecasting: Principles and Practice, the Pythonic Way* (2025)](books/hyndman-fpp-pythonic/) | 119 | 114 | 3 | 2 | – |
| [Shumway and Stoffer, *Time Series Analysis and Its Applications*, 5th ed. (2025)](books/shumway-stoffer-time-series/) | 84 | 82 | 1 | 1 | – |
| [Becketti, *Introduction to Time Series Using Stata*, rev. ed. (2020)](books/becketti-time-series-stata/) | 335 | 329 | 4 | 2 | – |
| [Paccagnini, *Macroeconometrics* (2026)](books/paccagnini-macroeconometrics/) | 183 | 183 | 0 | 0 | – |
| ***Financial econometrics*** | | | | | |
| [Brooks, *Introductory Econometrics for Finance*, 4th ed. (2019)](books/brooks-econometrics-for-finance/) | 127 | 120 | 4 | 3 | – |
| [Ruppert and Matteson, *Statistics and Data Analysis for Financial Engineering*, 2nd ed. (2015)](books/ruppert-matteson-sdafe/) | 122 | 106 | 4 | 12 | – |
| [Tsay, *An Introduction to Analysis of Financial Data with R* (2012)](books/tsay-financial-data-r/) | 105 | 86 | 11 | 8 | – |
| ***Programming for economists and related texts*** | | | | | |
| [Turrell, *Coding for Economists*](books/turrell-coding-for-economists/) | 102 | 99 | 1 | 2 | – |
| [James, Witten, Hastie, Tibshirani and Taylor, *An Introduction to Statistical Learning with Applications in Python* (2023)](books/islp-statistical-learning/) | 90 | 89 | 0 | 0 | 1 |
| [Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*](books/rey-geographic-data-science/) | 41 | 29 | 4 | 7 | 1 |
| **Total (49 books)** | **13,931** | **13,429** | **191** | **191** | **120** |

Each book folder holds one Python script per chapter, the executed notebooks,
the matching Stata do-files, the book's own code (`original/`) and the full
parity report (`parity/PARITY.md`).

## Roadmap

As of December 2026, of the 13,931 results compared, 13,429 (96.4%) agree,
191 are close, 120 agree within Monte Carlo error and 191 differ. Reading the
note on each of the 191 differences in the books' `parity/PARITY.md` sorts
them into five causes:

| Cause | Count | Remedy | Where |
|---|--:|---|---|
| A StatsPAI bug or missing feature | 65 | fix it | StatsPAI |
| A different convention: the same quantity defined or reported differently (16 of them only count N differently) | 41 | add a Stata-compatible option to StatsPAI and use it in the checks | StatsPAI, this repository |
| Stata's optimizer stops at a local optimum, or a quirk of the Stata command | 35 | rerun the do-files from several starting values with tighter convergence, so both programs reach the same optimum | this repository |
| No unique solution, or a numerically ill-posed problem (several quantile-regression solutions, synthetic-control weights, near collinearity, perfect separation) | 35 | compare what is identified (the objective value, the fitted values) | this repository |
| Not yet explained | 15 | investigate one by one | this repository |

The milestones follow these causes; each says how many differences remain
once it is done.

### Milestone 1: fix StatsPAI (65; at most 126 differences left)

The problem reports, one per book, are in [`StatsPAI-problems/`](StatsPAI-problems/).

- [ ] Spatial econometrics (12): `sp.sar` and `sp.sem` switch silently to an approximate log-determinant when n > 5000 and give no observed-information standard errors; the spatial GMM instruments and moments differ from `spregress`; `sp.getis_ord_g` reports the variance of its permutation draws
- [ ] Discrete choice and limited dependent variables (11): `sp.clogit` keeps only groups with exactly one positive outcome; `brant_test` is not Brant's test; `sp.ologit` refuses a two-category outcome; `sp.mprobit` uses a simulated likelihood; `sp.ivprobit` standard errors are wrong with badly scaled regressors; `sp.truncreg` does not converge; `sp.nbreg` stores an incomplete covariance matrix; `sp.tobit` log likelihood
- [ ] GARCH models (8): observed-information standard errors; the optimizer stops at a lower local maximum
- [ ] Frequency and survey weights (6): N and robust standard errors of logit and probit with frequency weights; `sp.svydesign` refuses zero weights
- [ ] Panel FGLS and Driscoll–Kraay (6): `panels='correlated'` is ignored; the panel variances under AR(1) errors; no lag option
- [ ] Mixed models (5): accuracy of the default Gauss–Hermite points; no robust standard errors in `sp.mixed`; `sp.melogit` and `sp.meologit` stop short of the maximum
- [ ] Missing estimators (3): `did_multiplegt_stat`; the weights of `csdid`
- [ ] Other (14): collinear B-spline columns, a year dummy missing from system GMM, collinear predictors in synthetic control, first differences and the Hausman test in `sp.panel`, `ph_test` ignoring the robust variance, the unstructured GEE correlation, no support option in `sp.rdplot`, the quantile type of the IQR, `sp.nls` stopping early, a local optimum of `sp.factor`

### Milestone 2: align conventions, rerun Stata (76; about 50 differences left)

- [ ] Add Stata-compatible options to StatsPAI for the convention differences: how N is counted, doubling one-sided p-values, default bandwidths, kernel boundaries, HC0 against HC1, the GARCH stationarity constraint (41)
- [ ] Rerun from several starting values the examples where Stata stops at a local optimum (`synth, nested`, ARIMA, finite mixtures), and report the objective value of both programs (35)

### Milestone 3: examples without a unique answer (50; only documented exceptions left)

- [ ] Compare what is identified when the solution is not unique or the problem is ill-posed, with a new "same objective" status in `tools/compare.py` (35)
- [ ] Resolve the 15 open cases: the lasso selection of Clarke's Chapter 9 (8), the unbalanced panel of de Chaisemartin and D'Haultfœuille's Chapter 8 (4), the EM convergence of interactive fixed effects (2), a wild-bootstrap confidence interval (1)

### Milestone 4: keep checking, add books

- [ ] Review the 191 close results and tighten those caused by convergence tolerances to agreement
- [ ] Rerun all 49 books after each StatsPAI release and update the numbers on this page (CI already runs `tools/compare.py` for every book)
- [ ] Replicate the books on the [waiting list](#waiting-list)

## StatsPAI

[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) is an open-source
Python toolkit for econometrics and causal inference (MIT licence,
`pip install statspai`, Python ≥ 3.10), developed and maintained by the
Stanford REAP team. It has three design goals:

1. **Correspondence with common Stata and R commands.** The functionality of
   `reghdfe`, `ivreg2`, `csdid`, `rdrobust`, `synth`, `fixest`, `did` and
   others is available through one interface (`import statspai as sp`),
   covering linear regression, instrumental variables, panel data,
   difference-in-differences, regression discontinuity, synthetic control,
   double machine learning and matching.
2. **Structured estimation results.** Each estimator returns a result object
   holding the coefficients, the variance matrix and diagnostics; an MCP
   server lets other programs, AI agents included, call, diagnose and
   tabulate them.
3. **No proprietary software.** No Stata or R licence or session is needed.

This repository serves as an external check on StatsPAI: published textbook
examples test its numbers, and the differences found are reported back and
fixed. The table maps common Stata commands to StatsPAI calls:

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

Each chapter script names the Stata command above every StatsPAI call and
links the part of the book's own code it follows; each book's README lists
its chapters and known differences. The scripts are plain Python in
[jupytext](https://jupytext.readthedocs.io/) percent format: they run as
scripts or open as notebooks in VS Code or Jupyter, and the executed versions
are in `notebooks/`.

## How parity is checked

1. The do-files in `stata/` run every example in Stata 18 and export each
   coefficient, standard error, N and test statistic with two helper programs
   ([`tools/stata`](tools/stata)).
2. [`tools/compare.py`](tools/compare.py) runs the Python scripts, collects
   every result named after an example (`ex8_4`, `ex15_5_robust`, …),
   compares it with the Stata export term by term and writes
   `parity/PARITY.md`.
3. Each result is classed as identical, close, different or Monte Carlo by
   its largest relative difference (definitions above). Every result that is
   not identical gets a written reason; the code is never tuned to force a
   match.

The Stata results are committed, so the [CI workflow](.github/workflows/parity.yml)
re-checks every book against the latest StatsPAI release on every push and
once a week, without Stata. A StatsPAI release that changes any number breaks
the build.

## The list

The *Code* column gives the languages of the book's companion code, with
links; *Free online* marks books that can be read online at no cost; the last
column links the replication in this repository with the number of results
identical to Stata out of the number compared.

- [Introductory and general econometrics](#introductory-and-general-econometrics)
- [Causal inference and program evaluation](#causal-inference-and-program-evaluation)
- [Microeconometrics and panel data](#microeconometrics-and-panel-data)
- [Time series and forecasting](#time-series-and-forecasting)
- [Financial econometrics](#financial-econometrics)
- [Programming for economists and related texts](#programming-for-economists-and-related-texts)
- [Waiting list](#waiting-list)

### Introductory and general econometrics

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | data: [Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) |  | [7th ed.: 369 / 369](books/wooldridge-introductory-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | Python: [code](https://github.com/danielbr2/U.FIE) | yes | [285 / 285](books/heiss-using-python-intro-econometrics/) |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | R | yes | [270 / 270](books/heiss-using-r-intro-econometrics/) |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) (companion to Stock & Watson) | Hanck, Arnold, Gerber, Schmelzer | R: [code](https://github.com/mca91/EconometricsWithR) | yes | [288 / 291](books/hanck-econometrics-with-r/) |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | Stata: [replication files and data](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) |  | [287 / 287](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) (companion to Stock & Watson, 2026) | Doğan, Taşpınar | Python: [data](https://github.com/osmdogan/datasets) | yes | [356 / 368](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | R, Stata: supplements |  | [1,022 / 1,039](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) (for POE 4e) | Colonescu | R: [data](https://github.com/ccolonescu/PoEdata) | yes | [226 / 228](books/colonescu-poe-with-r/) |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | Stata: [files](https://www.stata.com/texts/s4poe5/) |  | [1,022 / 1,039](books/principles-of-econometrics/) |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | R, Stata, MATLAB: [programs](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [data](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) |  | [752 / 757](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | R |  | [58 / 58](books/hansen-probability-statistics/) |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | R: [AER](https://cran.r-project.org/package=AER) |  | [139 / 141](books/kleiber-zeileis-applied-econometrics-with-r/) |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | Stata: [data](https://www.stata-press.com/data/imeus2.html) |  | [357 / 366](books/baum-modern-econometrics-stata/) |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | Python, R, Stata: [code](https://github.com/gabors-data-analysis/da_case_studies) |  | [385 / 393](books/bekes-kezdi-data-analysis/) |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | Python, R, Excel | yes | [104 / 105](books/core-doing-economics/) |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | R: [site](https://sites.google.com/view/microeconometricswithr/) |  | [136 / 138](books/adams-learning-microeconometrics-r/) |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata ed. 2021) | Imai | R, Stata |  | [182 / 183](books/imai-quantitative-social-science/) |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (*Econometrics and Stata Applications*, in Chinese, 2e, 2024) | Chen Qiang | Stata: [data and programs](http://www.econometrics-stata.com/col.jsp?id=101) |  | [299 / 326](books/chen-econometrics-stata/) |

### Causal inference and program evaluation

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Causal Inference: The Mixtape*](https://mixtape-1ed.netlify.app/) (2021) | Cunningham | Python, R, Stata: [code and data](https://github.com/scunning1975/mixtape) | yes | [312 / 312](books/causal-inference-mixtape/) |
| [*Causal Inference: The Remix*](https://mixtape.scunning.com/) (2nd ed. of *The Mixtape*, Yale University Press, 2026) | Cunningham | R, Stata: in [each chapter](https://mixtape.scunning.com/); [data](https://github.com/scunning1975/mixtape) (the RD chapter also uses [causal-inference-class](https://github.com/scunning1975/causal-inference-class)) | yes (online edition still being revised) |  |
| [*The Effect*](https://theeffectbook.net/) (2e, 2025) | Huntington-Klein | Python, R, Stata: [data](https://github.com/NickCH-K/causaldata) | yes | [141 / 142](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | Python: [code](https://github.com/matheusfacure/python-causality-handbook) | yes | [200 / 204](books/facure-brave-and-true/) |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | Python: [code](https://github.com/matheusfacure/causal-inference-in-python-code) |  | [150 / 151](books/facure-causal-inference-in-python/) |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | Stata: [official](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), Python, R, Stata: [community](https://github.com/vikjam/mostly-harmless-replication) |  | [1,376 / 1,379](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | Stata: [do-files](https://www.masteringmetrics.com/resources/), [data](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) |  | [425 / 427](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | Python, R, Stata, SAS: [code and data](https://miguelhernan.org/whatifbook) | yes | [427 / 430](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | Python, R, Stata code: [2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | yes | [288 / 365](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | Python, R: [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | yes | [100 / 121](books/causalml-book/) |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | R: [code](https://github.com/r-causal/causal-inference-in-R) | yes | [139 / 146](books/barrett-causal-inference-in-r/) |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | R: [code and data](https://doi.org/10.7910/DVN/ZX3VEV) | yes | [145 / 181](books/ding-first-course-causal-inference/) |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (due December 2026) | de Chaisemartin, D'Haultfœuille | R, Stata: `ssc install cc_xd_didtextbook` |  | [75 / 93](books/de-chaisemartin-dhaultfoeuille-did/) |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | Python, R: [code](https://github.com/jeremylhour/ml4econometrics) |  | [56 / 62](books/gaillac-lhour-ml-econometrics/) |

### Microeconometrics and panel data

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 2 vols) | Cameron, Trivedi | Stata: [do-files and data](https://www.stata-press.com/data/mus2.html) |  | [864 / 908](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | Stata: [data](https://www.stata.com/texts/eacsap/), [UCLA examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/) |  | [121 / 122](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | Stata: [programs](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) |  | [497 / 508](books/cameron-trivedi-microeconometrics-mma/) |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | R: [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) |  | [124 / 129](books/croissant-millo-panel-data-r/) |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | Stata: SPost13 |  | [388 / 405](books/long-freese-categorical-dependent-variables/) |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | Stata: [data](https://www.stata-press.com/data/mlmus4.html) |  | [171 / 194](books/rabe-hesketh-skrondal-multilevel/) |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | Stata: [data](https://www.stata-press.com/data/ivrm2.html) |  | [219 / 224](books/mitchell-interpreting-regression-models/) |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | Python, R, Stata: [code and data](https://www.damianclarke.net/books/microeconometrics/) |  | [174 / 223](books/clarke-applied-microeconometrics/) |
| *Microeconometrics with R* (2025) | Croissant | R: [micsr](https://cran.r-project.org/package=micsr), [book source](https://github.com/ycroissant/micsr_book) |  | [285 / 293](books/croissant-microeconometrics-with-r/) |

### Time series and forecasting

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | R: [fpp3](https://github.com/robjhyndman/fpp3) · Python | yes | [114 / 119](books/hyndman-fpp-pythonic/) |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | R: [astsa](https://github.com/nickpoison/astsa) |  | [82 / 84](books/shumway-stoffer-time-series/) |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | Stata: [data](https://www.stata-press.com/data/itsus1r.html) |  | [329 / 335](books/becketti-time-series-stata/) |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | R |  |  |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | Python, R, MATLAB: [code and data](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) |  | [183 / 183](books/paccagnini-macroeconometrics/) |

### Financial econometrics

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | Python, R, Stata, EViews guides |  | [120 / 127](books/brooks-econometrics-for-finance/) |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | Python, R: [code](https://github.com/tidy-finance/website) | yes |  |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | R |  | [106 / 122](books/ruppert-matteson-sdafe/) |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | R |  | [86 / 105](books/tsay-financial-data-r/) |

### Programming for economists and related texts

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | Python: [code](https://github.com/bashtage/python-introduction) | yes |  |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | Python | yes | [99 / 102](books/turrell-coding-for-economists/) |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | Python, Julia | yes |  |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | Python, R: [ISLP](https://github.com/intro-stat-learning/ISLP) | yes | [89 / 90](books/islp-statistical-learning/) |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | R, Stan | yes |  |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | Python: [code](https://github.com/gdsbook/book) | yes | [29 / 41](books/rey-geographic-data-science/) |

### The first ten books: sources of code and data

The first ten books replicated here all have code and data released by their
authors or publisher:

| # | Book | Official code | Data | Main methods |
|:-:|---|---|---|---|
| 1 | [Angrist, Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | Stata: [one do-file bundle per table](https://www.masteringmetrics.com/resources/) | [all data](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | Randomized trials, regression, IV, RD, DiD |
| 2 | [Angrist, Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | Stata: [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive) · Python, R, Stata: [community](https://github.com/vikjam/mostly-harmless-replication) | with the code (.dta) | Matching, 2SLS, robust and clustered SEs, RD, DiD |
| 3 | [Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD* (2020, 2024)](books/practical-introduction-rd/) | Python, R, Stata: [Foundations](https://github.com/rdpackages-replication/CIT_2020_CUP) · [Extensions](https://github.com/rdpackages-replication/CIT_2024_CUP) | with the code (.dta / .csv) | rdrobust, rddensity, rdplot, local randomization |
| 4 | [Hill, Griffiths, Lim, *Principles of Econometrics* 5e (Adkins, Hill, *Using Stata for POE5*)](books/principles-of-econometrics/) | Stata: [all do-files](https://www.stata.com/texts/s4poe5/s4poe5_dofiles.zip) | [all Stata data](https://www.stata.com/texts/s4poe5/s4poe5_statadata.zip) | OLS, ARCH/GARCH, VAR/VEC, unit roots, panel, limited dependent variables |
| 5 | [Cameron, Trivedi, *Microeconometrics Using Stata* 2e (2022)](books/microeconometrics-using-stata/) | Stata: [mus2.zip](https://www.stata-press.com/data/mus2/mus2.zip) (do-files and data) | with the code | Count models, quantile regression, nonlinear panel, GMM, bootstrap, lasso |
| 6 | [Hernán, Robins, *Causal Inference: What If* (2020)](books/causal-inference-what-if/) | [Stata](https://miguelhernan.org/s/stata_part2.zip) · [R](https://miguelhernan.org/s/Rcode_WhatIf_part2.zip) · [Python](https://github.com/jrfiedler/causal_inference_python_code) · R, Stata: [Murray](https://remlapmot.github.io/cibookex-r/) | [nhefs.dta](https://miguelhernan.org/s/nhefs.dta) | IPW, g-formula, propensity scores, IV, g-estimation, survival |
| 7 | [Stock, Watson, *Introduction to Econometrics* 4e (2019)](books/stock-watson-introduction-to-econometrics/) | Stata: [replication files](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) · R: [*Econometrics with R*](https://www.econometrics-with-r.org/) | same page | HAC SEs, panel, IV, time series |
| 8 | [Huntington-Klein, *The Effect* 2e (2025)](books/the-effect/) | Python, R, Stata: inside [each chapter](https://theeffectbook.net/) | [causaldata](https://github.com/NickCH-K/causaldata) | Matching, DiD, event study, fixed effects, synthetic control |
| 9 | [Hansen, *Econometrics* (2022)](books/hansen-econometrics/) | R, Stata, MATLAB: [all programs](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip) | [all data](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | GMM, bootstrap, nonparametrics, threshold models |
| 10 | [Wooldridge, *Econometric Analysis of Cross Section and Panel Data* 2e (2010)](books/wooldridge-cross-section-panel/) | Stata: [UCLA OARC examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/) (some chapters) | [Stata data](https://www.stata.com/texts/eacsap/) | Graduate companion to Wooldridge's introductory book |

### Waiting list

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

## Citation

If this repository is useful for your research or teaching, please cite it as:

```bibtex
@misc{wang2026econbooks,
  author       = {Wang, Bryce},
  title        = {Econometrics Textbooks with Code: Replications in {StatsPAI} Checked against {Stata}},
  year         = {2026},
  howpublished = {\url{https://github.com/brycewang-stanford/awesome-econometric-books-with-code}},
  note         = {Stanford REAP}
}
```

When you use StatsPAI, please also cite the reference given in the
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) repository.

## License

Code: [MIT](LICENSE). The books belong to their authors and publishers. This
repository reproduces no book text, only code that re-runs the published
examples on the public data.

---

<div align="center">

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/brycewang-stanford/StatsPAI"><img src="images/statspai-logo.png" alt="StatsPAI" width="240" /></a>
    </td>
    <td width="40"></td>
    <td align="center">
      <img src="images/stanford-reap-logo.png" alt="Stanford REAP - Center on China's Economy & Institutions" width="300" />
    </td>
  </tr>
</table>

<sub><strong>Stanford REAP × StatsPAI</strong></sub>

</div>

<!-- BEGIN statspai-ecosystem (generated from brycewang-stanford/ecosystem.json) -->

## StatsPAI ecosystem

- **Library.** [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (causal inference and econometrics in Python, checked against R and Stata)
- **Tools and evidence.** [stata-code](https://github.com/brycewang-stanford/stata-code) (lets coding agents, Jupyter and VS Code drive Stata) · [statspai-book](https://github.com/brycewang-stanford/statspai-book) (Causal Inference with AI Agents, an online book in progress) · [awesome-econometric-books-with-code](https://github.com/brycewang-stanford/awesome-econometric-books-with-code) (49 textbooks redone in Python, checked against Stata) · [p-hacking-skills](https://github.com/brycewang-stanford/p-hacking-skills) (measures specification search by coding agents)
- **Skills and workflows.** [Auto-Empirical-Research-Skills](https://github.com/brycewang-stanford/Auto-Empirical-Research-Skills) (agent skills for empirical research) · [Awesome-Journal-Skills](https://github.com/brycewang-stanford/Awesome-Journal-Skills) (journal-specific skill packs) · [Free-Research-Crew](https://github.com/brycewang-stanford/Free-Research-Crew) (a crew of RA agents, you stay the PI) · [Paper-WorkFlow](https://github.com/brycewang-stanford/Paper-WorkFlow) (staged workflow from idea to draft)

<!-- END statspai-ecosystem -->
