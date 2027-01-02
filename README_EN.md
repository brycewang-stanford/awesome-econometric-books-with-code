<p align="center"><b>English</b> · <a href="README.md">简体中文</a></p>

<p align="center"><a href="https://brycewang-stanford.github.io/awesome-econometric-books-with-code/?lang=en"><img src="images/banner.jpg" alt="100 econometrics textbooks. Data + code. Free. Book 1 is our own, and the book itself is free too." width="100%"></a></p>

# Econometrics Textbooks with Code: Replications in StatsPAI, Checked against Stata

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

<div align="center">

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/brycewang-stanford/StatsPAI"><img src="images/statspai-logo.png" alt="StatsPAI" width="200" /></a>
    </td>
    <td width="24"></td>
    <td align="center">
      <img src="images/stanford-reap-logo.png" alt="Stanford REAP - Center on China's Economy & Institutions" width="250" />
    </td>
  </tr>
</table>

<sub><strong>Stanford REAP × StatsPAI</strong> · developed and maintained by the Stanford REAP team</sub>

</div>

<p align="center"><b><a href="https://brycewang-stanford.github.io/awesome-econometric-books-with-code/?lang=en">🔎 Find your textbook: type a title, go straight to the code</a></b><br>
<sub>100 econometrics textbooks, data and code shared for free. Every book in Stata and Python, 50+ also in R.<br>The first one is our own, and <b>the book itself is free too</b>.</sub></p>

<table align="center">
  <tr>
    <td width="150"><a href="books/causal-inference-with-ai-agents/"><img src="books/causal-inference-with-ai-agents/cover.jpg" alt="Cover of Causal Inference with AI Agents" width="140"></a></td>
    <td>
      <b>First on the shelf: our own textbook</b><br>
      <b><i>Causal Inference with AI Agents</i></b>, by Bryce Wang and Scott Rozelle<br>
      From the <b>Rural Education Action Program (REAP) team at Stanford University</b><br><br>
      <b>🎁 Not just the data and code: the book itself is free.</b> All 37 chapters, in English and Chinese, to read online or download as PDF or EPUB.<br>
      Methods coded in Python, Stata and R.<br><br>
      <b><a href="https://brycewang-stanford.github.io/statspai-book/">Read online</a> · <a href="books/causal-inference-with-ai-agents/">Code and data</a> · <a href="https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents.pdf">Free PDF</a> · <a href="https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents.epub">Free EPUB</a></b>
    </td>
  </tr>
</table>

This repository has two parts. The first is a curated list of 105
econometrics textbooks that come with code in **Python, R, Stata and other languages**;
101 of them have a folder in this repository, and the first is our own. The
second is a Python replication of 99 of these books: the examples of
each book are recomputed with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and compared with
the output of Stata 18 number by number — coefficients, standard errors, test
statistics and the sample size N.
For one more book (Khandker et al., *Handbook on Impact Evaluation*) the
replication is written, but its data must be downloaded from the World Bank
after accepting its terms of use, so it is not yet checked against Stata; see [the list](#the-list).

<p align="center"><a href="#replication-results"><img src="images/covers-wall.jpg" alt="Covers of our own textbook and the 99 books replicated here" width="760"></a></p>
<p align="center"><sub>First our own textbook, from the Stanford REAP team, then the 99 books replicated here. Click the image for each book's replication results.</sub></p>

Econometrics is taught mostly in Stata and R. The question examined here is
whether a textbook worked through in Python from start to finish yields the
same numerical results as the original. Of the 19,785 results compared
in the 99 books checked so far,
19,530 (98.7%) agree with the reference to a relative difference of
10⁻⁴ or less. The reference is Stata 18, except for 44 results where the Stata
command is wrong, does not reach the optimum, or defines the quantity differently
from the book's R code. These are compared with R, and each book's report gives
the reason. Another 227 simulated results agree within Monte Carlo error, and 16
results without a unique solution reach the same optimum. Of the remaining 12, 11
are within 10⁻² and one is slightly above; the [roadmap](#roadmap) gives the causes.

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge Example 15.1. Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

To study one method, read the chapter of our own book,
[*Causal Inference with AI Agents*](https://brycewang-stanford.github.io/statspai-book/), and then see how the classic textbooks' examples compute in Python, and how close they come to Stata.

| Method | Online book | Textbooks reproduced here |
|---|---|---|
| Randomized experiments | [Ch. 4](https://brycewang-stanford.github.io/statspai-book/chapters/04-potential-outcomes.html), [Ch. 5](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html), [Ch. 7](https://brycewang-stanford.github.io/statspai-book/chapters/07-cluster-block-power.html) | [Gerber and Green](books/gerber-green-field-experiments/); [Imbens and Rubin](books/imbens-rubin-causal-inference/) |
| Causal graphs and bias | [Ch. 11](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html), [Ch. 12](https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html) | [Cunningham](books/causal-inference-mixtape/); [Molak](books/molak-causal-discovery-python/) |
| Matching and propensity scores | [Ch. 15](https://brycewang-stanford.github.io/statspai-book/chapters/15-propensity-score.html) | [Guo and Fraser](books/guo-fraser-propensity-score/); [Rosenbaum](books/rosenbaum-design-observational-studies/) |
| Doubly robust and targeted learning | [Ch. 16](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html) | [*Targeted Learning in R*](books/tlverse-targeted-learning/); [Ding](books/ding-first-course-causal-inference/) |
| Double machine learning and heterogeneity | [Ch. 17](https://brycewang-stanford.github.io/statspai-book/chapters/17-double-ml.html), [Ch. 18](https://brycewang-stanford.github.io/statspai-book/chapters/18-heterogeneous-effects.html) | [*Applied Causal Inference Powered by ML and AI*](books/causalml-book/); [Facure](books/facure-causal-inference-in-python/) |
| Instrumental variables | [Ch. 20](https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html) | [Angrist and Pischke](books/mostly-harmless-econometrics/); [Wooldridge](books/wooldridge-introductory-econometrics/) |
| Regression discontinuity | [Ch. 21](https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html) | [Cattaneo, Idrobo and Titiunik](books/practical-introduction-rd/); [Huntington-Klein](books/the-effect/) |
| Panel data and fixed effects | [Ch. 22](https://brycewang-stanford.github.io/statspai-book/chapters/22-panel-data.html) | [Baltagi](books/baltagi-panel-data/); [Wooldridge (panel)](books/wooldridge-cross-section-panel/) |
| Difference-in-differences | [Ch. 23](https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html), [Ch. 24](https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html) | [de Chaisemartin and D'Haultfœuille](books/de-chaisemartin-dhaultfoeuille-did/); [Cunningham](books/causal-inference-mixtape/) |
| Synthetic control | [Ch. 25](https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html) | [Cunningham](books/causal-inference-mixtape/); [Facure](books/facure-causal-inference-in-python/) |
| G-methods and survival | [Ch. 26](https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html), [Ch. 27](https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html) | [Hernán and Robins](books/causal-inference-what-if/); [Barrett et al.](books/barrett-causal-inference-in-r/) |
| Mediation | [Ch. 28](https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html) | [Wodtke and Zhou](books/wodtke-zhou-causal-mediation/) |

## Contents

- [Replication results](#replication-results)
- [Roadmap](#roadmap)
- [StatsPAI](#statspai)
- [How parity is checked](#how-parity-is-checked)
- [The list](#the-list)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [Citation](#citation)

## Replication results

The table reports, book by book, the comparison with Stata 18. The columns are:

- **Identical**: largest relative difference at most 10⁻⁴, the float storage limit of `.dta` data (most results agree to 10⁻¹⁰);
- **Close**: largest relative difference at most 10⁻²;
- **Differ**: largest relative difference above 10⁻²;
- **Monte Carlo**: both sides are simulated (for example a permutation p-value) and agree within three Monte Carlo standard errors;
- **Same optimum**: the estimator has no unique solution and the two programs stop at different ones, but the objective value agrees (to 10⁻⁴).

The reference is not always the default run of a Stata command. Where that stops at
a worse local optimum, or an MCMC chain does not converge, the do-file uses several
starting values, tighter tolerances or a program of its own. Where the Stata command
is wrong, or defines the quantity differently from the book's R code, the comparison
is with R (16 results; the scripts are in each book's `r/` folder). Every such case is
noted in the do-file and in the report.

A difference does not mean that StatsPAI is wrong. Common causes are Stata's
optimizer stopping early at its default tolerance (`arima`, `arch`, `synth`),
estimators without a unique solution (quantile regression, synthetic-control
weights) and errors in StatsPAI itself. The cause of each one is given in the
book's `parity/PARITY.md`.

| Book | Compared | Identical | Close | Differ | Monte Carlo | Same optimum |
|---|--:|--:|--:|--:|--:|--:|
| ***Our own textbook (Stanford REAP team)*** | | | | | | |
| [Wang and Rozelle, *Causal Inference with AI Agents* (2026)](books/causal-inference-with-ai-agents/) | not counted | – | – | – | – | – |
| ***Introductory and general econometrics*** | | | | | | |
| [Wooldridge, *Introductory Econometrics: A Modern Approach*, 7th ed. (2020)](books/wooldridge-introductory-econometrics/) | 369 | 369 | 0 | 0 | – | – |
| [Heiss and Brunner, *Using Python for Introductory Econometrics*, 2nd ed. (2024)](books/heiss-using-python-intro-econometrics/) | 286 | 286 | 0 | 0 | – | – |
| [Heiss, *Using R for Introductory Econometrics*, 2nd ed. (2020)](books/heiss-using-r-intro-econometrics/) | 275 | 275 | 0 | 0 | – | – |
| [Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*](books/hanck-econometrics-with-r/) | 291 | 289 | 0 | 0 | 2 | – |
| [Stock and Watson, *Introduction to Econometrics*, 4th ed. (2019)](books/stock-watson-introduction-to-econometrics/) | 287 | 287 | 0 | 0 | – | – |
| [Doğan and Taşpınar, *Introduction to Econometrics with Python* (2026)](books/dogan-econometrics-with-python/) | 368 | 359 | 0 | 0 | 9 | – |
| [Hill, Griffiths and Lim, *Principles of Econometrics*, 5th ed. (2018)](books/principles-of-econometrics/) | 1,049 | 1,049 | 0 | 0 | – | – |
| [Colonescu, *Principles of Econometrics with R*](books/colonescu-poe-with-r/) | 230 | 230 | 0 | 0 | – | – |
| [Hansen, *Econometrics* (2022)](books/hansen-econometrics/) | 759 | 757 | 2 | 0 | – | – |
| [Hansen, *Probability and Statistics for Economists* (2022)](books/hansen-probability-statistics/) | 58 | 58 | 0 | 0 | – | – |
| [Kleiber and Zeileis, *Applied Econometrics with R* (2008)](books/kleiber-zeileis-applied-econometrics-with-r/) | 147 | 146 | 1 | 0 | – | – |
| [Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd ed. (2026)](books/baum-modern-econometrics-stata/) | 369 | 369 | 0 | 0 | – | – |
| [Békés and Kézdi, *Data Analysis for Business, Economics, and Policy* (2021)](books/bekes-kezdi-data-analysis/) | 396 | 396 | 0 | 0 | – | – |
| [CORE Econ, *Doing Economics*](books/core-doing-economics/) | 105 | 105 | 0 | 0 | – | – |
| [Adams, *Learning Microeconometrics with R* (2021)](books/adams-learning-microeconometrics-r/) | 139 | 139 | 0 | 0 | – | – |
| [Imai, *Quantitative Social Science* (2017)](books/imai-quantitative-social-science/) | 183 | 183 | 0 | 0 | – | – |
| [Chen, *Econometrics and Stata Applications* (in Chinese), 2nd ed. (2024)](books/chen-econometrics-stata/) | 326 | 325 | 0 | 0 | – | 1 |
| [Heiss and Brunner, *Using Julia for Introductory Econometrics* (2023)](books/heiss-using-julia-intro-econometrics/) | 260 | 260 | 0 | 0 | – | – |
| [Gould, Pitblado and Poi, *Maximum Likelihood Estimation with Stata*, 5th ed.](books/gould-ml-stata/) | 30 | 30 | 0 | 0 | – | – |
| [Hardin and Hilbe, *Generalized Linear Models and Extensions*, 4th ed.](books/hardin-hilbe-glm/) | 180 | 177 | 0 | 0 | 3 | – |
| [Ramírez-Hassan, *Introduction to Bayesian Econometrics: A GUIded Toolkit using R*](books/ramirez-hassan-bayesian-econometrics/) | 75 | 60 | 0 | 0 | 15 | – |
| [Henderson and Parmeter, *Applied Nonparametric Econometrics* (2015)](books/henderson-parmeter-nonparametric/) | 69 | 69 | 0 | 0 | – | – |
| [Thompson, *Bayesian Analysis with Stata*](books/thompson-bayesian-stata/) | 53 | 41 | 0 | 0 | 12 | – |
| [Cameron, *Analysis of Economics Data: An Introduction to Econometrics* (2022)](books/cameron-analysis-economics-data/) | 362 | 360 | 0 | 0 | 2 | – |
| [Greene, *Econometric Analysis*, 8th ed. (2018)](books/greene-econometric-analysis/) | 185 | 183 | 0 | 0 | 2 | – |
| [Verbeek, *A Guide to Modern Econometrics*, 5th ed. (2017)](books/verbeek-modern-econometrics/) | 126 | 126 | 0 | 0 | – | – |
| [Hayashi, *Econometrics* (2000)](books/hayashi-econometrics/) | 112 | 112 | 0 | 0 | – | – |
| [Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods*, 2nd ed. (2019)](books/chan-koop-bayesian-methods/) | 39 | 29 | 0 | 0 | 10 | – |
| ***Causal inference and program evaluation*** | | | | | | |
| [Cunningham, *Causal Inference: The Mixtape* (2021)](books/causal-inference-mixtape/) | 312 | 312 | 0 | 0 | – | – |
| [Huntington-Klein, *The Effect*, 2nd ed. (2025)](books/the-effect/) | 144 | 144 | 0 | 0 | – | – |
| [Facure, *Causal Inference for the Brave and True*](books/facure-brave-and-true/) | 204 | 204 | 0 | 0 | – | – |
| [Facure, *Causal Inference in Python* (2023)](books/facure-causal-inference-in-python/) | 151 | 151 | 0 | 0 | – | – |
| [Angrist and Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | 1,384 | 1,381 | 2 | 0 | – | 1 |
| [Angrist and Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | 427 | 427 | 0 | 0 | – | – |
| [Hernán and Robins, *Causal Inference: What If* (2020)](books/causal-inference-what-if/) | 435 | 434 | 0 | 0 | – | 1 |
| [Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression Discontinuity Designs* (2020, 2024)](books/practical-introduction-rd/) | 365 | 309 | 0 | 0 | 56 | – |
| [Chernozhukov, Hansen, Kallus, Spindler and Syrgkanis, *Applied Causal Inference Powered by ML and AI* (2024)](books/causalml-book/) | 121 | 121 | 0 | 0 | – | – |
| [Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*](books/barrett-causal-inference-in-r/) | 147 | 147 | 0 | 0 | – | – |
| [Ding, *A First Course in Causal Inference* (2024)](books/ding-first-course-causal-inference/) | 181 | 148 | 0 | 0 | 33 | – |
| [de Chaisemartin and D'Haultfœuille, *Causal Inference with Differences-in-Differences* (2026)](books/de-chaisemartin-dhaultfoeuille-did/) | 95 | 88 | 2 | 1 | 4 | – |
| [Gaillac and L'Hour, *Machine Learning for Econometrics* (2025)](books/gaillac-lhour-ml-econometrics/) | 65 | 62 | 0 | 0 | – | 3 |
| [Murnane and Willett, *Methods Matter: Improving Causal Inference in Educational and Social Science Research*](books/murnane-willett-methods-matter/) | 188 | 188 | 0 | 0 | – | – |
| [Gerber and Green, *Field Experiments: Design, Analysis, and Interpretation* (2012)](books/gerber-green-field-experiments/) | 92 | 82 | 0 | 0 | 10 | – |
| [Rosenbaum, *An Introduction to the Theory of Observational Studies* (2025)](books/rosenbaum-observational-studies-theory/) | 48 | 48 | 0 | 0 | – | – |
| [Guo and Fraser, *Propensity Score Analysis: Statistical Methods and Applications*, 2nd ed.](books/guo-fraser-propensity-score/) | 142 | 142 | 0 | 0 | – | – |
| [Wodtke and Zhou, *Causal Mediation Analysis* (2026)](books/wodtke-zhou-causal-mediation/) | 44 | 44 | 0 | 0 | – | – |
| [Rosenbaum, *Design of Observational Studies*, 2nd ed. (2020)](books/rosenbaum-design-observational-studies/) | 59 | 59 | 0 | 0 | – | – |
| [Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences: An Introduction* (2015)](books/imbens-rubin-causal-inference/) | 47 | 42 | 0 | 0 | 5 | – |
| [Blair, Coppock and Humphreys, *Research Design in the Social Sciences: Declaration, Diagnosis, and Redesign* (2023)](books/blair-coppock-humphreys-research-design/) | 162 | 162 | 0 | 0 | – | – |
| [Molak, *Causal Inference and Discovery in Python* (2023)](books/molak-causal-discovery-python/) | 43 | 43 | 0 | 0 | – | – |
| [van der Laan et al., *Targeted Learning in R*](books/tlverse-targeted-learning/) | 26 | 25 | 0 | 0 | – | 1 |
| [Gertler, Martinez, Premand, Rawlings and Vermeersch, *Impact Evaluation in Practice*, 2nd ed. (2016)](books/gertler-impact-evaluation-practice/) | 60 | 60 | 0 | 0 | – | – |
| [Cunningham, *Causal Inference: The Remix* (2026)](books/causal-inference-remix/) | 213 | 208 | 0 | 0 | 5 | – |
| [Huber, *Causal Analysis: Impact Evaluation and Causal Machine Learning with Applications in R* (2023)](books/huber-causal-analysis/) | 48 | 47 | 0 | 0 | 1 | – |
| ***Microeconometrics and panel data*** | | | | | | |
| [Cameron and Trivedi, *Microeconometrics Using Stata*, 2nd ed. (2022)](books/microeconometrics-using-stata/) | 964 | 958 | 2 | 0 | 1 | 3 |
| [Wooldridge, *Econometric Analysis of Cross Section and Panel Data* (2010)](books/wooldridge-cross-section-panel/) | 122 | 122 | 0 | 0 | – | – |
| [Cameron and Trivedi, *Microeconometrics: Methods and Applications* (2005)](books/cameron-trivedi-microeconometrics-mma/) | 512 | 512 | 0 | 0 | – | – |
| [Croissant and Millo, *Panel Data Econometrics with R* (2018)](books/croissant-millo-panel-data-r/) | 138 | 138 | 0 | 0 | – | – |
| [Long and Freese, *Regression Models for Categorical Dependent Variables Using Stata*, 3rd ed. (2014)](books/long-freese-categorical-dependent-variables/) | 408 | 408 | 0 | 0 | – | – |
| [Rabe-Hesketh and Skrondal, *Multilevel and Longitudinal Modeling Using Stata*, 4th ed. (2022)](books/rabe-hesketh-skrondal-multilevel/) | 268 | 268 | 0 | 0 | – | – |
| [Mitchell, *Interpreting and Visualizing Regression Models Using Stata*, 2nd ed. (2021)](books/mitchell-interpreting-regression-models/) | 232 | 231 | 0 | 0 | – | 1 |
| [Clarke, *Applied Microeconometrics* (2026)](books/clarke-applied-microeconometrics/) | 229 | 199 | 1 | 0 | 25 | 4 |
| [Croissant, *Microeconometrics with R* (2025)](books/croissant-microeconometrics-with-r/) | 295 | 295 | 0 | 0 | – | – |
| [Bogetoft and Otto, *Benchmarking with DEA, SFA, and R* (2011)](books/bogetoft-otto-benchmarking/) | 12 | 12 | 0 | 0 | – | – |
| [Jones, Rice, Bago d’Uva and Balia, *Applied Health Economics*, 2nd ed. (2012)](books/jones-applied-health-economics/) | 211 | 211 | 0 | 0 | – | – |
| [Rossi, Allenby and McCulloch, *Bayesian Statistics and Marketing* (2005)](books/rossi-allenby-bayesian-marketing/) | 34 | 27 | 0 | 0 | 7 | – |
| [Cameron and Trivedi, *Regression Analysis of Count Data*, 2nd ed. (2013)](books/cameron-trivedi-count-data/) | 311 | 310 | 0 | 0 | 1 | – |
| [Baltagi, *Econometric Analysis of Panel Data*, 6th ed. (2021)](books/baltagi-panel-data/) | 97 | 97 | 0 | 0 | – | – |
| [Train, *Discrete Choice Methods with Simulation*, 2nd ed. (2009)](books/train-discrete-choice/) | 41 | 41 | 0 | 0 | – | – |
| [Arel-Bundock, *Model to Meaning: How to Interpret Statistical Models in R and Python* (2026)](books/arel-bundock-model-to-meaning/) | 132 | 132 | 0 | 0 | – | – |
| ***Time series and forecasting*** | | | | | | |
| [Hyndman et al., *Forecasting: Principles and Practice, the Pythonic Way* (2025)](books/hyndman-fpp-pythonic/) | 119 | 119 | 0 | 0 | – | – |
| [Shumway and Stoffer, *Time Series Analysis and Its Applications*, 5th ed. (2025)](books/shumway-stoffer-time-series/) | 109 | 109 | 0 | 0 | – | – |
| [Becketti, *Introduction to Time Series Using Stata*, rev. ed. (2020)](books/becketti-time-series-stata/) | 391 | 391 | 0 | 0 | – | – |
| [Paccagnini, *Macroeconometrics* (2026)](books/paccagnini-macroeconometrics/) | 183 | 183 | 0 | 0 | – | – |
| [Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*, 2nd ed. (2026)](books/shumway-stoffer-time-series-data-analysis/) | 145 | 145 | 0 | 0 | – | – |
| [Tsay, *Multivariate Time Series Analysis with R and Financial Applications* (2014)](books/tsay-multivariate-time-series/) | 121 | 121 | 0 | 0 | – | – |
| [Bauwens, Lubrano and Richard, *Bayesian Inference in Dynamic Econometric Models*](books/bauwens-bayesian-dynamic/) | 28 | 28 | 0 | 0 | – | – |
| [Pfaff, *Analysis of Integrated and Cointegrated Time Series with R*, 2nd ed. (2008)](books/pfaff-cointegrated-time-series/) | 118 | 118 | 0 | 0 | – | – |
| [Tsay and Chen, *Nonlinear Time Series Analysis*](books/tsay-chen-nonlinear-time-series/) | 49 | 49 | 0 | 0 | – | – |
| [Cryer and Chan, *Time Series Analysis with Applications in R*, 2nd ed. (2008)](books/cryer-chan-time-series/) | 147 | 147 | 0 | 0 | – | – |
| [Hamilton, *Time Series Analysis* (1994)](books/hamilton-time-series/) | 112 | 112 | 0 | 0 | – | – |
| [Enders, *Applied Econometric Time Series*, 4th ed.](books/enders-applied-time-series/) | 289 | 289 | 0 | 0 | – | – |
| [Tsay, *Analysis of Financial Time Series*, 3rd ed. (2010)](books/tsay-analysis-financial-time-series/) | 112 | 112 | 0 | 0 | – | – |
| ***Financial econometrics*** | | | | | | |
| [Brooks, *Introductory Econometrics for Finance*, 4th ed. (2019)](books/brooks-econometrics-for-finance/) | 129 | 129 | 0 | 0 | – | – |
| [Ruppert and Matteson, *Statistics and Data Analysis for Financial Engineering*, 2nd ed. (2015)](books/ruppert-matteson-sdafe/) | 140 | 140 | 0 | 0 | – | – |
| [Tsay, *An Introduction to Analysis of Financial Data with R* (2012)](books/tsay-financial-data-r/) | 133 | 133 | 0 | 0 | – | – |
| [Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R*, 2nd ed.](books/pfaff-financial-risk-modelling/) | 72 | 71 | 1 | 0 | – | – |
| [Zivot, *Introduction to Computational Finance and Financial Econometrics with R*](books/zivot-computational-finance/) | 96 | 96 | 0 | 0 | – | – |
| [Daníelsson, *Financial Risk Forecasting* (2011)](books/danielsson-financial-risk-forecasting/) | 55 | 55 | 0 | 0 | – | – |
| ***Programming for economists and related texts*** | | | | | | |
| [Turrell, *Coding for Economists*](books/turrell-coding-for-economists/) | 102 | 102 | 0 | 0 | – | – |
| [James, Witten, Hastie, Tibshirani and Taylor, *An Introduction to Statistical Learning with Applications in Python* (2023)](books/islp-statistical-learning/) | 98 | 97 | 0 | 0 | 1 | – |
| [Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*](books/rey-geographic-data-science/) | 42 | 41 | 0 | 0 | 1 | – |
| [Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th ed.](books/kohler-kreuter-data-analysis-stata/) | 157 | 157 | 0 | 0 | – | – |
| [McNulty, *Handbook of Regression Modeling in People Analytics*, 2nd ed.](books/mcnulty-people-analytics/) | 103 | 88 | 0 | 0 | 15 | – |
| [Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R*, 2nd ed. (2013)](books/bivand-applied-spatial-data-r/) | 70 | 68 | 0 | 0 | 2 | – |
| [Sargent and Stachurski, *QuantEcon Lectures*](books/quantecon-lectures/) | 40 | 40 | 0 | 0 | – | – |
| [Gelman, Hill and Vehtari, *Regression and Other Stories* (2020)](books/gelman-hill-vehtari-ros/) | 85 | 80 | 0 | 0 | 5 | – |
| [Sheppard, *Introduction to Python for Econometrics, Statistics and Data Analysis*, 5th ed. (2021)](books/sheppard-python-econometrics/) | 62 | 62 | 0 | 0 | – | – |
| [Taddy, *Business Data Science* (2019)](books/taddy-business-data-science/) | 141 | 140 | 0 | 0 | – | 1 |
| **Total (99 books)** | **19,785** | **19,530** | **11** | **1** | **227** | **16** |

Our own textbook shows its Python, Stata and R code and output side by side in
the text, and is not counted in the total.

Each other book folder holds one Python script per chapter, the executed notebooks,
the matching Stata do-files, the book's own code (`original/`) and the full
parity report (`parity/PARITY.md`).

### Data to be obtained by hand: parts skipped for now

The data of the books or chapters below cannot be downloaded automatically:
some need an account or the acceptance of terms of use and a manual download,
others are not public. These parts are skipped for now and are not in the
table above; those marked *manual download* can be run once the files are in
the cache folder the book's README names.

| Book | Skipped | Data | How to get them |
|---|---|---|---|
| [Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (2010)](books/khandker-impact-evaluation-handbook/) | the whole book (Chapters 12–16); code and do-files are written | Bangladesh microcredit data, World Bank Microdata Library study 436 | manual download: log in and accept the terms of use |
| [Jones, Rice, Bago d’Uva and Balia, *Applied Health Economics* (2012)](books/jones-applied-health-economics/) | Chapters 4 and 11 | SHARE; European Community Household Panel (ECHP) | manual download: registered data users only |
| [Baltagi, *Econometric Analysis of Panel Data* (2021)](books/baltagi-panel-data/) | Tables 5.8, 7.4, 8.6–8.7, 11.1–11.2 | OECD unemployment panel, foreign aid data, democracy panel, labour force participation extract | Tables 11.1–11.2: manual download (openICPSR login); the rest have no open copy |
| [Verbeek, *A Guide to Modern Econometrics* (2017)](books/verbeek-modern-econometrics/) | examples using the 12 data sets only in the 5th edition (`capm5`, `madoff`, …) | Wiley's 5th-edition data | manual download: Wiley instructor login |
| [Angrist and Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | Chapter 2; Tables 1.5–1.6, 3.1–3.2 | Oregon Health Insurance Experiment; Dale–Krueger admissions data; KIPP lottery data | Tables 1.5–1.6: manual download (NBER login); the rest are not public |
| [Angrist and Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | Tables 3.2.1, 3.3.1, 4.1.3, 4.4.2–4.4.3, 4.6.1, 5.2.3 | NLSY; census extracts as SAS files only; dead links | not public or not obtainable |
| [Adams, *Learning Microeconometrics with R* (2021)](books/adams-learning-microeconometrics-r/) | some examples of Chapters 3, 6 and 7 | Dominick's scanner data, NFL play-by-play, savings experiment | not public |
| [Gaillac and L'Hour, *Machine Learning for Econometrics* (2025)](books/gaillac-lhour-ml-econometrics/) | Chapter 6 (Nevo cereal demand), Chapter 9 (JTPA) | Nevo data, `jtpa2.dta` | not public |

*Tidy Finance* and Bali, Engle and Murray's *Empirical Asset Pricing*, which
have no folder yet, use mainly CRSP and Compustat from WRDS (a subscription),
so they are not replicated for now.

## Roadmap

As of December 2026 (StatsPAI 1.64.0), of the 19,785 results compared in 99 books, 19,530 (98.7%) agree,
227 agree within Monte Carlo error, 16 reach the same optimum, 11 are close and 1 differs
(188 differed with StatsPAI 1.48.0, 32 with 1.62.0). The 12 that are close or differ have three causes;
none is traced to a known error in StatsPAI:

| Cause | Count | Examples | Remarks |
|---|--:|---|---|
| No unique solution, or rounding decides | 5 | quantile regressions with several solutions (*Mostly Harmless*, Chapter 7, 2; Clarke, Chapter 8, 1); tied weights in synthetic difference-in-differences and the high-order polynomial of `did_multiplegt_stat` (de Chaisemartin and D'Haultfœuille, Chapters 4 and 8, 1 each) | the quantile regressions have the same objective value on both sides; in the other two, renumbering the units changes Stata's own result. The one result that differs is of this kind |
| Simulation error in the reference | 3 | the multinomial probits of Hansen, Chapter 26 (2); a sup-t critical value in de Chaisemartin and D'Haultfœuille, Chapter 6 | Stata simulates the probabilities where StatsPAI uses quadrature; the critical value is simulated on both sides |
| A flat likelihood or several maxima | 4 | standard errors of a nested logit and a truncated regression (Cameron and Trivedi, Chapters 18 and 19); ARIMA models in Kleiber and Zeileis, Chapter 6, and Pfaff, Chapter 13 | several starting values and tighter tolerances were tried |

### Done (December 2026)

- [x] StatsPAI 1.49 to 1.62 fixed most of the 47 original bugs and missing features and added Stata-compatible options, which the scripts now use
- [x] Where Stata stopped at a local optimum, the do-files use several starting values or tighter tolerances
- [x] Where a Stata command is wrong or defines the quantity differently, the comparison is with R (`PARITY_REF` in `tools/compare.py`)
- [x] Where the solution is not unique, the objective value is compared (`PARITY_OBJECTIVE`, "same optimum"); coefficients without a finite estimate are left out, as noted in the reports
- [x] Quantities that are zero by construction are compared on a declared scale (`PARITY_ZERO`)
- [x] The 8 cases that were unexplained (the lasso of Clarke's Chapter 9) are explained and resolved
- [x] StatsPAI 1.63.0: the unstructured correlation of `sp.gee` is aligned by time; the Heywood bound of factor analysis can be set (`lower=`); randomization p-values can follow Stata's rule (`pvalue="doubled"`), so those of the regression discontinuity book are compared with Stata again
- [x] StatsPAI 1.64.0: `sp.arima` finds higher maxima it used to miss, which removes the 3 differences in Brooks, Chapter 11; `sp.logit` and `sp.probit` apply Stata's perfect-prediction rule in full and raise an error when one regressor separates the outcome completely; `sp.regress` treats highly correlated regressors as R or Stata does
- [x] The 154 close results were reviewed one by one; 143 now agree
- [x] The regressions on 420 controls in Clarke's Chapter 9 use `collinear="stata"`, which omits the same variables as Stata

### Next

- [ ] Rerun all 99 books after each StatsPAI release and update the numbers on this page (CI already runs `tools/compare.py` for every book)
- [ ] Once the data are downloaded by hand, run the [parts skipped for now](#data-to-be-obtained-by-hand-parts-skipped-for-now) (all of Khandker; chapters of Jones, Baltagi, Verbeek and *Mastering 'Metrics*)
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
The book marked *⏸ code ready, data to download by hand*, Khandker, Koolwal and Samad's
*Handbook on Impact Evaluation*, has its StatsPAI version and Stata do-files,
but its data must be downloaded from the World Bank Microdata Library after
accepting the terms of use, so it is not yet checked against Stata; the
steps are in the [book's README](books/khandker-impact-evaluation-handbook/).

- [Our own textbook (Stanford REAP team)](#our-own-textbook-stanford-reap-team)
- [Introductory and general econometrics](#introductory-and-general-econometrics)
- [Causal inference and program evaluation](#causal-inference-and-program-evaluation)
- [Microeconometrics and panel data](#microeconometrics-and-panel-data)
- [Time series and forecasting](#time-series-and-forecasting)
- [Financial econometrics](#financial-econometrics)
- [Programming for economists and related texts](#programming-for-economists-and-related-texts)
- [Waiting list](#waiting-list)

### Our own textbook (Stanford REAP team)

| Book | Authors | Code | Free online | Folder here |
|---|---|---|:-:|:-:|
| [*Causal Inference with AI Agents*](https://brycewang-stanford.github.io/statspai-book/) ([Chinese edition](https://brycewang-stanford.github.io/statspai-book/zh/), 2026) | Bryce Wang, Scott Rozelle (Stanford REAP) | [Python, Stata, R](https://github.com/brycewang-stanford/statspai-book) | Yes | [code, data and notebooks](books/causal-inference-with-ai-agents/) |

### Introductory and general econometrics

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | data: [Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) |  | [7th ed.: 369 / 369](books/wooldridge-introductory-econometrics/) |
| [*Using Julia for Introductory Econometrics*](https://urfie.net/downloads/PDF/UJfIE_web.pdf) (2023) | Heiss, Brunner | [Authors’ Julia scripts using WooldridgeDatasets](https://github.com/danielbr2/U.FIE/tree/main/Julia) | yes | [260 / 260](books/heiss-using-julia-intro-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | Python: [code](https://github.com/danielbr2/U.FIE) | yes | [286 / 286](books/heiss-using-python-intro-econometrics/) |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | R | yes | [275 / 275](books/heiss-using-r-intro-econometrics/) |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) (companion to Stock & Watson) | Hanck, Arnold, Gerber, Schmelzer | R: [code](https://github.com/mca91/EconometricsWithR) | yes | [288 / 291](books/hanck-econometrics-with-r/) |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | Stata: [replication files and data](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) |  | [287 / 287](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) (companion to Stock & Watson, 2026) | Doğan, Taşpınar | Python: [data](https://github.com/osmdogan/datasets) | yes | [358 / 368](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | R, Stata: supplements |  | [1,040 / 1,049](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) (for POE 4e) | Colonescu | R: [data](https://github.com/ccolonescu/PoEdata) | yes | [230 / 230](books/colonescu-poe-with-r/) |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | Stata: [files](https://www.stata.com/texts/s4poe5/) |  | [1,040 / 1,049](books/principles-of-econometrics/) |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | R, Stata, MATLAB: [programs](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [data](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) |  | [754 / 759](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | R |  | [58 / 58](books/hansen-probability-statistics/) |
| [*Maximum Likelihood Estimation with Stata*](https://www.stata-press.com/data/ml5.html) (5e) | Gould, Pitblado, Poi | [Publisher’s Stata programs and datasets (ZIP)](https://www.stata-press.com/data/ml5/ml5.zip) |  | [30 / 30](books/gould-ml-stata/) |
| [*Generalized Linear Models and Extensions*](https://www.stata-press.com/data/glmext4.html) (4e) | Hardin, Hilbe | [Publisher’s Stata programs and datasets (ZIP)](https://www.stata-press.com/data/hh4/glme4.zip) |  | [177 / 180](books/hardin-hilbe-glm/) |
| [*Introduction to Bayesian Econometrics: A GUIded Toolkit using R*](https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/) | Ramírez-Hassan | [Authors’ R application, simulated data (DataSim) and empirical data (DataApp)](https://github.com/besmarter/BSTApp) | yes | [60 / 75](books/ramirez-hassan-bayesian-econometrics/) |
| [*Applied Nonparametric Econometrics*](https://www.the-smooth-operators.com/replication) (2015) | Henderson, Parmeter | [Authors’ chapter R scripts and application data, including housing prices](https://www.the-smooth-operators.com/replication) |  | [68 / 69](books/henderson-parmeter-nonparametric/) |
| [*Bayesian Analysis with Stata*](https://www.stata-press.com/data/bas.html) | Thompson | [Publisher’s Stata programs and datasets (ZIP)](https://www.stata-press.com/data/bas/bas.zip) |  | [41 / 53](books/thompson-bayesian-stata/) |
| [*Analysis of Economics Data: An Introduction to Econometrics*](https://cameron.econ.ucdavis.edu/aed/aeddata.html) (2022) | A. Colin Cameron | [Author’s data](https://cameron.econ.ucdavis.edu/aed/aeddata.html), [R scripts](https://cameron.econ.ucdavis.edu/aed/aedRprograms.html), [Stata and Gretl programs](https://cameron.econ.ucdavis.edu/aed/aedprograms.html) |  | [359 / 362](books/cameron-analysis-economics-data/) |
| [*Econometric Analysis*](https://pages.stern.nyu.edu/~wgreene/Text/Frame1.htm) (8e, 2018) | Greene | [Author’s datasets by table](https://pages.stern.nyu.edu/~wgreene/Text/Edition7/tablelist8new.htm) · [selected R replications by Negash](https://solomonegash.com/econometrics/greene8/) |  | [183 / 185](books/greene-econometric-analysis/) |
| [*A Guide to Modern Econometrics*](https://www.wiley.com/en-us/a-guide-to-modern-econometrics-5th-edition-p-9781119401155) (5e, 2017) | Verbeek | [Wiley chapter datasets (instructor login)](https://bcs.wiley.com/he-bcs/Books?action=resource&bcsId=10946&itemId=1119148650&resourceId=43281) · [R and Stata replications by Negash](https://solomonegash.com/econometrics/verbeek5/) |  | [125 / 126](books/verbeek-modern-econometrics/) |
| [*Econometrics*](https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics) (2000) | Hayashi | [Author’s exercise data](https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics) · [hayashir: R replications and data by Lachlan Deer](https://github.com/lachlandeer/hayashir) |  | [112 / 112](books/hayashi-econometrics/) |
| [*Bayesian Econometric Methods*](https://web.ics.purdue.edu/~jltobias/bayesmethods.html) (2e, 2019) | Chan, Koop, Poirier, Tobias | [Authors’ MATLAB exercise programs, datasets and required helper files](https://web.ics.purdue.edu/~jltobias/bayesmethods.html) |  | [29 / 39](books/chan-koop-bayesian-methods/) |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | R: [AER](https://cran.r-project.org/package=AER) |  | [144 / 147](books/kleiber-zeileis-applied-econometrics-with-r/) |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | Stata: [data](https://www.stata-press.com/data/imeus2.html) |  | [368 / 369](books/baum-modern-econometrics-stata/) |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | Python, R, Stata: [code](https://github.com/gabors-data-analysis/da_case_studies) |  | [395 / 396](books/bekes-kezdi-data-analysis/) |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | Python, R, Excel | yes | [105 / 105](books/core-doing-economics/) |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | R: [site](https://sites.google.com/view/microeconometricswithr/) |  | [136 / 138](books/adams-learning-microeconometrics-r/) |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata ed. 2021) | Imai | R, Stata |  | [183 / 183](books/imai-quantitative-social-science/) |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (*Econometrics and Stata Applications*, in Chinese, 2e, 2024) | Chen Qiang | Stata: [data and programs](http://www.econometrics-stata.com/col.jsp?id=101) |  | [308 / 326](books/chen-econometrics-stata/) |

### Causal inference and program evaluation

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Methods Matter: Improving Causal Inference in Educational and Social Science Research*](https://stats.oarc.ucla.edu/other/examples/methods-matter/) | Murnane, Willett | [UCLA’s chapter index: Stata and SAS examples, with data distributed by permission of the authors](https://stats.oarc.ucla.edu/other/examples/methods-matter/) |  | [188 / 188](books/murnane-willett-methods-matter/) |
| [*Field Experiments: Design, Analysis, and Interpretation*](https://isps.yale.edu/field-experiments-design-analysis-and-interpretation) (2012) | Gerber, Green | [Yale Dataverse: R scripts and data indexed by textbook example](https://doi.org/10.60600/YU/VUH8KD) |  | [81 / 92](books/gerber-green-field-experiments/) |
| [*An Introduction to the Theory of Observational Studies*](https://link.springer.com/book/10.1007/978-3-031-90494-3) (2025) | Rosenbaum | [iTOS: R analyses and data from two observational studies](https://cran.r-project.org/package=iTOS) |  | [48 / 48](books/rosenbaum-observational-studies-theory/) |
| [*Propensity Score Analysis: Statistical Methods and Applications*](https://www.stata.com/bookstore/propensity-score-analysis/) (2e) | Guo, Fraser | [Chapter 3–11 examples and data for Stata; additional R code and data](https://ssw.unc.edu/psa/) |  | [142 / 142](books/guo-fraser-propensity-score/) |
| [*Causal Mediation Analysis*](https://causalmedanalysis.github.io/) (2026) | Wodtke, Zhou | [Authors’ R and Stata replication files and datasets](https://github.com/causalMedAnalysis/repFiles) |  | [44 / 44](books/wodtke-zhou-causal-mediation/) |
| [*Design of Observational Studies*](https://link.springer.com/book/10.1007/978-3-030-46405-9) (2e, 2020) | Rosenbaum | [Author’s DOS2 R package with datasets and worked examples](https://cran.r-project.org/package=DOS2) |  | [59 / 59](books/rosenbaum-design-observational-studies/) |
| [*Causal Inference for Statistics, Social, and Biomedical Sciences: An Introduction*](https://doi.org/10.1017/CBO9781139025751) (2015) | Imbens, Rubin | [Matsuura’s R/Stan replication and CSV data for §10.7](https://github.com/MatsuuraKentaro/reproducing_references/tree/main/Imbens_and_Rubin_2015/chap10) |  | [42 / 47](books/imbens-rubin-causal-inference/) |
| [*Handbook on Impact Evaluation: Quantitative Methods and Practices*](https://doi.org/10.1596/978-0-8213-8028-4) (2010) | Khandker, Koolwal, Samad | [World Bank Stata programs and Bangladesh microcredit exercise data](https://microdata.worldbank.org/index.php/catalog/436) | yes | [⏸ code ready, data to download by hand](books/khandker-impact-evaluation-handbook/) |
| [*Research Design in the Social Sciences: Declaration, Diagnosis, and Redesign*](https://book.declaredesign.org/) (2023) | Blair, Coppock, Humphreys | [Authors’ rdss package with R helper functions and companion data](https://declaredesign.org/r/rdss/) | yes | [162 / 162](books/blair-coppock-humphreys-research-design/) |
| [*Causal Inference and Discovery in Python*](https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python) (2023) | Molak | [Dataset directory for the publisher’s chapter notebooks](https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python/tree/main/data) |  | [43 / 43](books/molak-causal-discovery-python/) |
| [*Targeted Learning in R*](https://tlverse.org/tlverse-handbook/) (online draft) | van der Laan, Coyle, Hejazi, Malenica, Phillips, Hubbard | [Authors’ R source](https://github.com/tlverse/tlverse-handbook) · [example datasets](https://tlverse.org/tlverse-handbook/example-datasets.html) | yes | [24 / 25](books/tlverse-targeted-learning/) |
| [*Impact Evaluation in Practice*](https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice) (2e, 2016) | Gertler, Martinez, Premand, Rawlings, Vermeersch | [World Bank HISP case (Stata and data)](https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice) · [R translation by Beiser-McGrath](https://lfbeisermcgrath.github.io/rimpactevaluation/) · [HISP dataset](https://raw.githubusercontent.com/lfbeisermcgrath/rimpactevaluation/master/data/evaluation.dta) | yes | [60 / 60](books/gertler-impact-evaluation-practice/) |
| [*Causal Inference: The Mixtape*](https://mixtape-1ed.netlify.app/) (1st ed., 2021) | Cunningham | Python, R, Stata: [code and data](https://github.com/scunning1975/mixtape) | yes | [312 / 312](books/causal-inference-mixtape/) |
| [*Causal Inference: The Remix*](https://mixtape.scunning.com/) (2nd ed. of *The Mixtape*, Yale University Press, 2026) | Cunningham | R, Stata: in [each chapter](https://mixtape.scunning.com/); [data](https://github.com/scunning1975/mixtape) (the RD chapter also uses [causal-inference-class](https://github.com/scunning1975/causal-inference-class)) | yes (online edition still being revised) | [208 / 213](books/causal-inference-remix/) |
| [*The Effect: An Introduction to Research Design and Causality*](https://doi.org/10.1201/9781003226055) (1st ed., 2021) | Nick Huntington-Klein | Python, R, Stata: [data](https://github.com/NickCH-K/causaldata) |  | [1st ed.: covered by the 2nd edition's replication](books/the-effect/) |
| [*The Effect: An Introduction to Research Design and Causality*](https://theeffectbook.net/) (2nd ed., 2025) | Nick Huntington-Klein | Python, R, Stata: [chapter code](https://theeffectbook.net/ch-PartialIdentification.html), [data](https://github.com/NickCH-K/causaldata) | yes | [144 / 144](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | Python: [code](https://github.com/matheusfacure/python-causality-handbook) | yes | [203 / 204](books/facure-brave-and-true/) |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | Python: [code](https://github.com/matheusfacure/causal-inference-in-python-code) |  | [150 / 151](books/facure-causal-inference-in-python/) |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | Stata: [official](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), Python, R, Stata: [community](https://github.com/vikjam/mostly-harmless-replication) |  | [1,381 / 1,384](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | Stata: [do-files](https://www.masteringmetrics.com/resources/), [data](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) |  | [425 / 427](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | Python, R, Stata, SAS: [code and data](https://miguelhernan.org/whatifbook) | yes | [432 / 435](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | Python, R, Stata code: [2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | yes | [309 / 365](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | Python, R: [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | yes | [118 / 121](books/causalml-book/) |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | R: [code](https://github.com/r-causal/causal-inference-in-R) | yes | [147 / 147](books/barrett-causal-inference-in-r/) |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | R: [code and data](https://doi.org/10.7910/DVN/ZX3VEV) | yes | [148 / 181](books/ding-first-course-causal-inference/) |
| [*Causal Analysis: Impact Evaluation and Causal Machine Learning with Applications in R*](https://mitpress.mit.edu/9780262545914/causal-analysis/) (2023) | Huber | R: [MIT Press R examples](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/14934/Causal_Analysis_R_examples.pdf); data in [causalweight](https://cran.r-project.org/package=causalweight) |  | [43 / 48](books/huber-causal-analysis/) |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (due December 2026) | de Chaisemartin, D'Haultfœuille | R, Stata: `ssc install cc_xd_didtextbook` |  | [84 / 93](books/de-chaisemartin-dhaultfoeuille-did/) |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | Python, R: [code](https://github.com/jeremylhour/ml4econometrics) |  | [61 / 65](books/gaillac-lhour-ml-econometrics/) |

### Microeconometrics and panel data

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Benchmarking with DEA, SFA, and R*](https://link.springer.com/book/10.1007/978-1-4419-7961-2) (2011) | Bogetoft, Otto | [Authors’ R package, worked efficiency examples and datasets including milkProd](https://cran.r-project.org/package=Benchmarking) |  | [12 / 12](books/bogetoft-otto-benchmarking/) |
| [*Applied Health Economics*](https://www.stata.com/bookstore/applied-health-economics/) (2e, 2012) | Jones, Rice, Bago d’Uva, Balia | [Authors’ chapter do-files and datasets, including BHPS and HALS extracts](https://www.york.ac.uk/economics/hedg/software/) |  | [203 / 211](books/jones-applied-health-economics/) |
| [*Bayesian Statistics and Marketing*](https://onlinelibrary.wiley.com/book/10.1002/0470863692) (1e, 2005) | Rossi, Allenby, McCulloch | [Authors’ bayesm R package with models and consumer datasets](https://cran.r-project.org/package=bayesm) |  | [27 / 34](books/rossi-allenby-bayesian-marketing/) |
| [*Regression Analysis of Count Data*](https://cameron.econ.ucdavis.edu/racd/count.html) (2e, 2013) | Cameron, Trivedi | [Authors’ chapter data and Stata programs, with selected R examples](https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html) |  | [307 / 311](books/cameron-trivedi-count-data/) |
| [*Econometric Analysis of Panel Data*](https://link.springer.com/book/10.1007/978-3-030-53953-5) (6e, 2021) | Baltagi | [Springer datasets (ZIP)](https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5) · [Stata replications by Negash](https://solomonegash.com/econometrics/baltagi/baltagi_panel_data_stata_code.html) |  | [96 / 97](books/baltagi-panel-data/) |
| [*Discrete Choice Methods with Simulation*](https://eml.berkeley.edu/books/choice2.html) (2e, 2009) | Train | [Author’s mixed logit MATLAB code, sample data and output](https://eml.berkeley.edu/Software/abstracts/train1006mxlmsl.html) | yes | [41 / 41](books/train-discrete-choice/) |
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 2 vols) | Cameron, Trivedi | Stata: [do-files and data](https://www.stata-press.com/data/mus2.html) |  | [946 / 964](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | Stata: [data](https://www.stata.com/texts/eacsap/), [UCLA examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/) |  | [122 / 122](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | Stata: [programs](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) |  | [508 / 512](books/cameron-trivedi-microeconometrics-mma/) |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | R: [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) |  | [138 / 138](books/croissant-millo-panel-data-r/) |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | Stata: SPost13 |  | [402 / 408](books/long-freese-categorical-dependent-variables/) |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | Stata: [data](https://www.stata-press.com/data/mlmus4.html) |  | [252 / 268](books/rabe-hesketh-skrondal-multilevel/) |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | Stata: [data](https://www.stata-press.com/data/ivrm2.html) |  | [228 / 232](books/mitchell-interpreting-regression-models/) |
| [*Model to Meaning: How to Interpret Statistical Models in R and Python*](https://marginaleffects.com/) (2026) | Arel-Bundock | Python, R: [marginaleffects](https://github.com/vincentarelbundock/marginaleffects); code in the text | yes | [131 / 132](books/arel-bundock-model-to-meaning/) |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | Python, R, Stata: [code and data](https://www.damianclarke.net/books/microeconometrics/) |  | [192 / 229](books/clarke-applied-microeconometrics/) |
| *Microeconometrics with R* (2025) | Croissant | R: [micsr](https://cran.r-project.org/package=micsr), [book source](https://github.com/ycroissant/micsr_book) |  | [293 / 295](books/croissant-microeconometrics-with-r/) |

### Time series and forecasting

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | R: [fpp3](https://github.com/robjhyndman/fpp3) · Python | yes | [118 / 119](books/hyndman-fpp-pythonic/) |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | R: [astsa](https://github.com/nickpoison/astsa) |  | [109 / 109](books/shumway-stoffer-time-series/) |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | Stata: [data](https://www.stata-press.com/data/itsus1r.html) |  | [383 / 391](books/becketti-time-series-stata/) |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | R |  | [107 / 112](books/tsay-analysis-financial-time-series/) |
| [*Time Series: A Data Analysis Approach Using R*](https://www.routledge.com/Time-Series-A-Data-Analysis-Approach-Using-R/Shumway-Stoffer/p/book/9781041031642) (2e, 2026) | Shumway, Stoffer | [Authors’ astsa package with R scripts and datasets](https://cran.r-project.org/package=astsa) |  | [144 / 145](books/shumway-stoffer-time-series-data-analysis/) |
| [*Multivariate Time Series Analysis with R and Financial Applications*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/multivariate-time-series-analysis-with-r-and-financial-applications) (2014) | Tsay | [MTS package; chapter data and selected R commands on the author’s site](https://cran.r-project.org/package=MTS) |  | [121 / 121](books/tsay-multivariate-time-series/) |
| [*Bayesian Inference in Dynamic Econometric Models*](https://academic.oup.com/book/6350) | Bauwens, Lubrano, Richard | [Authors’ programs and data for selected ARCH, money-demand and import-demand examples](https://perso.uclouvain.be/luc.bauwens/Bayes/bayesian.htm) |  | [28 / 28](books/bauwens-bayesian-dynamic/) |
| [*Analysis of Integrated and Cointegrated Time Series with R*](https://link.springer.com/book/10.1007/978-0-387-75967-8) (2e, 2008) | Pfaff | [Author’s urca R package with unit-root and cointegration examples and datasets](https://cran.r-project.org/package=urca) |  | [118 / 118](books/pfaff-cointegrated-time-series/) |
| [*Nonlinear Time Series Analysis*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/nonlinear-time-series-analysis) | Tsay, Chen | [NTS R package; the author’s book page supplies datasets and selected R commands](https://cran.r-project.org/package=NTS) |  | [48 / 49](books/tsay-chen-nonlinear-time-series/) |
| [*Time Series Analysis with Applications in R*](https://homepage.stat.uiowa.edu/~kchan/TSA.htm) (2e, 2008) | Cryer, Chan | [TSA datasets and functions; chapter R scripts on the author’s site](https://cran.r-project.org/package=TSA) |  | [145 / 147](books/cryer-chan-time-series/) |
| [*Time Series Analysis*](https://econweb.ucsd.edu/~jhamilto/software.htm#book) (1994) | Hamilton | [Selected R replications and datasets by Bell and Stigler (ZIP)](https://econweb.ucsd.edu/~jhamilto/RcompHam94_0.1.zip) |  | [112 / 112](books/hamilton-time-series/) |
| [*Applied Econometric Time Series*](https://time-series.net/home) (4e) | Enders | [RATS programs and manuals](https://www.time-series.net/manuals__code) · [chapter datasets](https://time-series.net/data_sets) |  | [285 / 289](books/enders-applied-time-series/) |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | Python, R, MATLAB: [code and data](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) |  | [183 / 183](books/paccagnini-macroeconometrics/) |

### Financial econometrics

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | Python, R, Stata, EViews guides |  | [123 / 129](books/brooks-econometrics-for-finance/) |
| [*Financial Risk Modelling and Portfolio Optimisation with R*](https://bpfaff.r-universe.dev/FRAPO) (2e) | Pfaff | [Author’s FRAPO package with R examples and financial datasets](https://cran.r-project.org/package=FRAPO) |  | [66 / 72](books/pfaff-financial-risk-modelling/) |
| [*Introduction to Computational Finance and Financial Econometrics with R*](https://bookdown.org/compfinezbook/introFinRbook/) | Zivot | [Online draft with R examples and stock-return data](https://bookdown.org/compfinezbook/introFinRbook/Return-Calculations.html) | yes | [96 / 96](books/zivot-computational-finance/) |
| [*Financial Risk Forecasting*](https://www.financialriskforecasting.com/) (2011) | Daníelsson | [Official R, MATLAB, Python and Julia listings with data files](https://www.financialriskforecasting.com/book-code/) |  | [55 / 55](books/danielsson-financial-risk-forecasting/) |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | Python, R: [code](https://github.com/tidy-finance/website) | yes | ⏸ data need a WRDS subscription; skipped for now |
| [*Empirical Asset Pricing: The Cross Section of Stock Returns*](https://www.wiley.com/en-us/empirical-asset-pricing-the-cross-section-of-stock-returns-p-9781118095041) (2016) | Bali, Engle, Murray | Python (Polars): Ian Gow's [reader's companion](https://iangow.github.io/eap_py/) (not by the book's authors; online draft), [code](https://github.com/iangow/eap_py) | yes (companion only) | ⏸ data need a WRDS subscription; skipped for now |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | R |  | [137 / 140](books/ruppert-matteson-sdafe/) |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | R |  | [127 / 133](books/tsay-financial-data-r/) |

### Programming for economists and related texts

| Book | Authors | Code | Free online | StatsPAI replication (identical / compared) |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | Python: [code](https://github.com/bashtage/python-introduction) | yes | [61 / 62](books/sheppard-python-econometrics/) |
| [*Data Analysis Using Stata*](https://www.stata-press.com/data/daus4.html) (4e) | Kohler, Kreuter, Haensch | [Publisher’s Stata programs and datasets (ZIP)](https://www.stata-press.com/data/daus4/daus4.zip) |  | [157 / 157](books/kohler-kreuter-data-analysis-stata/) |
| [*Handbook of Regression Modeling in People Analytics*](https://peopleanalytics-regression-book.org/) (2e) | McNulty | [R and Python examples in the chapters; companion datasets](https://cran.r-project.org/package=peopleanalyticsdata) | yes | [86 / 103](books/mcnulty-people-analytics/) |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | Python | yes | [102 / 102](books/turrell-coding-for-economists/) |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | Python, Julia | yes | [40 / 40](books/quantecon-lectures/) |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | Python, R: [ISLP](https://github.com/intro-stat-learning/ISLP) | yes | [97 / 98](books/islp-statistical-learning/) |
| [*Business Data Science: Combining Machine Learning and Economics to Optimize, Automate, and Accelerate Business Decisions*](https://www.mheducation.com/highered/product/business-data-science-combining-machine-learning-economics-optimize-automate-accelerate-business-decisions-taddy/M9781260452778.html) (2019) | Taddy | R: [code and data](https://github.com/TaddyLab/BDS) |  | [138 / 141](books/taddy-business-data-science/) |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | R, Stan | yes | [80 / 85](books/gelman-hill-vehtari-ros/) |
| [*Applied Spatial Data Analysis with R*](https://link.springer.com/book/10.1007/978-1-4614-7618-4) (2e, 2013) | Bivand, Pebesma, Gómez-Rubio | [Authors’ chapter data bundles and R scripts for the second edition](https://asdar-book.org/) |  | [63 / 69](books/bivand-applied-spatial-data-r/) |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | Python: [code](https://github.com/gdsbook/book) | yes | [40 / 42](books/rey-geographic-data-science/) |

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
| 《因果推断导论》 *Causal Inference* (Chinese translation) | Imbens, Rubin | Truth & Wisdom Press, 2025 | Chinese-edition code unverified; see the English edition above for a §10.7 replication |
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
├── cover.jpg          the cover
├── <name>_data.py     downloads and reads the book's data (some books)
├── chNN_<topic>.py    one StatsPAI script per chapter (jupytext percent format)
├── notebooks/         the same scripts, executed
├── stata/chNN.do      the reference run in Stata
├── r/, data/          R scripts and data files (some books)
├── original/          the book's own code (downloaded by fetch_original.py; copyright stays with its authors)
└── parity/            Stata's exported numbers and PARITY.md
tools/
├── compare.py         StatsPAI vs Stata, example by example
├── build_notebooks.py scripts → executed notebooks
├── fetch_original.py  downloads each book's own code into original/
├── import_statspai_book.py  generates the code of our own book from the statspai-book repository
├── cover_wall.py      builds the two cover walls of the READMEs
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
- **Tools and evidence.** [stata-code](https://github.com/brycewang-stanford/stata-code) (lets coding agents, Jupyter and VS Code drive Stata) · [statspai-book](https://github.com/brycewang-stanford/statspai-book) (Causal Inference with AI Agents, a free online book in English and Chinese) · [awesome-econometric-books-with-code](https://github.com/brycewang-stanford/awesome-econometric-books-with-code) (econometrics textbooks redone in Python and checked against Stata, number by number) · [p-hacking-lab](https://github.com/brycewang-stanford/p-hacking-lab) (measures specification search by coding agents)
- **Skills and workflows.** [Auto-Empirical-Research-Skills](https://github.com/brycewang-stanford/Auto-Empirical-Research-Skills) (agent skills for empirical research) · [Awesome-Journal-Skills](https://github.com/brycewang-stanford/Awesome-Journal-Skills) (journal-specific skill packs) · [Free-Research-Crew](https://github.com/brycewang-stanford/Free-Research-Crew) (a crew of RA agents, you stay the PI) · [Paper-WorkFlow](https://github.com/brycewang-stanford/Paper-WorkFlow) (staged workflow from idea to draft)

<!-- END statspai-ecosystem -->
