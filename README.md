<p align="center"><a href="README_EN.md">English</a> · <b>简体中文</b></p>

# 计量经济学教材及其代码：StatsPAI 复现与 Stata 核对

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

<sub><strong>Stanford REAP × StatsPAI</strong> · 由 Stanford REAP 团队开发与维护</sub>

</div>

本仓库包含两部分内容。第一部分是一份计量经济学教材清单，收录提供
**Python、R 或 Stata** 代码的教材。第二部分是其中 49 本教材的
Python 复现：每本书的例题都用
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) 重新计算，并与
Stata 18 的输出逐个数字比较，比较对象包括系数、标准误、检验统计量和样本量 N。

<p align="center"><a href="#教材封面"><img src="images/covers-wall.jpg" alt="本仓库复现的 49 本教材的封面" width="760"></a></p>
<p align="center"><sub>本仓库复现的 49 本教材。点击图片查看带链接的封面列表。</sub></p>

计量经济学教学以 Stata 和 R 为主。本仓库检验的问题是：用 Python 完整地重做
一本教材，能否得到与原书相同的数值结果。在已完成核对的 49 本教材的
13,931 个比较结果中，
13,429 个（96.4%）与 Stata 的相对误差不超过 10⁻⁴；若计入相对误差
不超过 10⁻² 的结果和蒙特卡洛误差范围内一致的模拟结果，这一比例为
98.6%。其余 191 个差异逐一记录了原因，消除这些差异的计划见[路线图](#路线图)。

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge 例 15.1。Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

## 目录

- [教材封面](#教材封面)
- [复现结果](#复现结果)
- [路线图](#路线图)
- [StatsPAI](#statspai)
- [一致性的核对方法](#一致性的核对方法)
- [教材清单](#教材清单)
- [快速开始](#快速开始)
- [仓库结构](#仓库结构)
- [引用](#引用)

## 教材封面

本仓库复现的全部 49 本教材，顺序与[复现结果](#复现结果)一致，点击封面进入该书的复现。
四本在线教材没有印刷封面，用书名卡代替：Colonescu 的 *Principles of Econometrics
with R*、Barrett 等的 *Causal Inference in R*、Facure 的 *Causal Inference for the
Brave and True* 和 Turrell 的 *Coding for Economists*（后两张书名卡上方是该书网站
的横幅图）。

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

## 复现结果

下表按教材类别列出每本书与 Stata 18 的比较结果。各列的含义如下：

- **一致**：最大相对误差不超过 10⁻⁴，即 `.dta` 数据浮点存储的精度（多数结果在 10⁻¹⁰ 以内）；
- **接近**：最大相对误差不超过 10⁻²；
- **不同**：最大相对误差大于 10⁻²；
- **蒙特卡洛**：两边都是模拟结果（例如置换检验的 p 值），二者之差在三倍蒙特卡洛标准误以内。

"不同"并不等于 StatsPAI 算错。常见原因包括：Stata 的优化算法在默认收敛标准下提前停止
（如 `arima`、`arch`、`synth`），估计量没有唯一解（如分位数回归、合成控制的权重），
以及 StatsPAI 本身的错误。每一项的原因都写在该书的 `parity/PARITY.md` 中；
复现过程中发现的 StatsPAI 问题按书汇总在 [`StatsPAI-problems/`](StatsPAI-problems/)。

| 教材 | 比较数 | 一致 | 接近 | 不同 | 蒙特卡洛 |
|---|--:|--:|--:|--:|--:|
| ***入门与综合计量经济学*** | | | | | |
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
| [陈强，《计量经济学及 Stata 应用》，第 2 版（2024）](books/chen-econometrics-stata/) | 326 | 299 | 9 | 18 | – |
| ***因果推断与政策评估*** | | | | | |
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
| ***微观计量与面板数据*** | | | | | |
| [Cameron and Trivedi, *Microeconometrics Using Stata*, 2nd ed. (2022)](books/microeconometrics-using-stata/) | 908 | 864 | 13 | 30 | 1 |
| [Wooldridge, *Econometric Analysis of Cross Section and Panel Data* (2010)](books/wooldridge-cross-section-panel/) | 122 | 121 | 0 | 1 | – |
| [Cameron and Trivedi, *Microeconometrics: Methods and Applications* (2005)](books/cameron-trivedi-microeconometrics-mma/) | 508 | 497 | 9 | 2 | – |
| [Croissant and Millo, *Panel Data Econometrics with R* (2018)](books/croissant-millo-panel-data-r/) | 129 | 124 | 1 | 4 | – |
| [Long and Freese, *Regression Models for Categorical Dependent Variables Using Stata*, 3rd ed. (2014)](books/long-freese-categorical-dependent-variables/) | 405 | 388 | 7 | 10 | – |
| [Rabe-Hesketh and Skrondal, *Multilevel and Longitudinal Modeling Using Stata*, 4th ed. (2022)](books/rabe-hesketh-skrondal-multilevel/) | 194 | 171 | 15 | 8 | – |
| [Mitchell, *Interpreting and Visualizing Regression Models Using Stata*, 2nd ed. (2021)](books/mitchell-interpreting-regression-models/) | 224 | 219 | 4 | 1 | – |
| [Clarke, *Applied Microeconometrics* (2026)](books/clarke-applied-microeconometrics/) | 223 | 174 | 5 | 19 | 25 |
| [Croissant, *Microeconometrics with R* (2025)](books/croissant-microeconometrics-with-r/) | 293 | 285 | 8 | 0 | – |
| ***时间序列与预测*** | | | | | |
| [Hyndman et al., *Forecasting: Principles and Practice, the Pythonic Way* (2025)](books/hyndman-fpp-pythonic/) | 119 | 114 | 3 | 2 | – |
| [Shumway and Stoffer, *Time Series Analysis and Its Applications*, 5th ed. (2025)](books/shumway-stoffer-time-series/) | 84 | 82 | 1 | 1 | – |
| [Becketti, *Introduction to Time Series Using Stata*, rev. ed. (2020)](books/becketti-time-series-stata/) | 335 | 329 | 4 | 2 | – |
| [Paccagnini, *Macroeconometrics* (2026)](books/paccagnini-macroeconometrics/) | 183 | 183 | 0 | 0 | – |
| ***金融计量经济学*** | | | | | |
| [Brooks, *Introductory Econometrics for Finance*, 4th ed. (2019)](books/brooks-econometrics-for-finance/) | 127 | 120 | 4 | 3 | – |
| [Ruppert and Matteson, *Statistics and Data Analysis for Financial Engineering*, 2nd ed. (2015)](books/ruppert-matteson-sdafe/) | 122 | 106 | 4 | 12 | – |
| [Tsay, *An Introduction to Analysis of Financial Data with R* (2012)](books/tsay-financial-data-r/) | 105 | 86 | 11 | 8 | – |
| ***经济学编程及相关教材*** | | | | | |
| [Turrell, *Coding for Economists*](books/turrell-coding-for-economists/) | 102 | 99 | 1 | 2 | – |
| [James, Witten, Hastie, Tibshirani and Taylor, *An Introduction to Statistical Learning with Applications in Python* (2023)](books/islp-statistical-learning/) | 90 | 89 | 0 | 0 | 1 |
| [Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*](books/rey-geographic-data-science/) | 41 | 29 | 4 | 7 | 1 |
| **合计（49 本）** | **13,931** | **13,429** | **191** | **191** | **120** |

每本书的目录下有逐章的 Python 脚本、已运行的 notebook、对应的 Stata do 文件、
原书自带的代码（`original/`）和完整的一致性报告（`parity/PARITY.md`）。

## 路线图

截至 2026 年 12 月，13,931 个比较结果中"一致" 13,429 个（96.4%），"接近" 191 个，
蒙特卡洛 120 个，"不同" 191 个。逐项阅读各书 `parity/PARITY.md` 的说明后，
191 个"不同"按原因分为五类：

| 原因 | 个数 | 办法 | 在哪里改 |
|---|--:|---|---|
| StatsPAI 的错误或缺少的功能 | 65 | 修复、补齐 | StatsPAI |
| 口径不同：同一个量的定义或报告方式不同（其中 16 个只是 N 的计法不同） | 41 | StatsPAI 增加与 Stata 一致的选项，核对时使用 | StatsPAI、本仓库 |
| Stata 的优化停在局部最优，或 Stata 命令本身的问题 | 35 | do-file 改用多组初值和更严的收敛标准，使两边到达同一最优点 | 本仓库 |
| 解不唯一或数值病态（分位数回归的多重解、合成控制的权重、近似共线、完全分离） | 35 | 改为比较可识别的量（目标函数值、拟合值） | 本仓库 |
| 原因尚未查明 | 15 | 逐项排查 | 本仓库 |

下面的里程碑按这五类排列，每一步都写明完成后"不同"还剩多少。

### 里程碑 1：修复 StatsPAI（65 个，"不同"降到 126 个以内）

问题报告按书汇总在 [`StatsPAI-problems/`](StatsPAI-problems/)。

- [ ] 空间计量（12 个）：`sp.sar`、`sp.sem` 在 n > 5000 时不加提示地改用近似对数行列式，也不给观测信息矩阵标准误；空间 GMM 的工具变量和矩条件与 `spregress` 不同；`sp.getis_ord_g` 报告的是置换抽样的方差
- [ ] 离散选择与受限因变量（11 个）：`sp.clogit` 只保留恰有一个正结果的组；`brant_test` 不是 Brant 检验；`sp.ologit` 拒绝只有两类的结果；`sp.mprobit` 用模拟似然；`sp.ivprobit` 在变量尺度悬殊时标准误错误；`sp.truncreg` 不收敛；`sp.nbreg` 的协方差矩阵不完整；`sp.tobit` 的对数似然
- [ ] GARCH 类模型（8 个）：观测信息矩阵标准误；优化停在较低的局部最优
- [ ] 频率权重与调查权重（6 个）：带频率权重的 logit、probit 的 N 和稳健标准误；`sp.svydesign` 拒绝零权重
- [ ] 面板 FGLS 与 Driscoll–Kraay（6 个）：`panels='correlated'` 被忽略；AR(1) 情形下面板方差的算法；没有 lag 选项
- [ ] 混合模型（5 个）：默认 Gauss–Hermite 积分点的精度；`sp.mixed` 没有稳健标准误；`sp.melogit`、`sp.meologit` 未达到最大值
- [ ] 缺少的估计量（3 个）：`did_multiplegt_stat`；`csdid` 的权重
- [ ] 其他（14 个）：B 样条列的共线、系统 GMM 漏掉一个年份虚拟变量、合成控制中共线的预测变量、`sp.panel` 的一阶差分和 Hausman 检验、`ph_test` 忽略稳健方差、GEE 的非结构化相关矩阵、`sp.rdplot` 没有 support 选项、IQR 的分位数类型、`sp.nls` 提前停止、`sp.factor` 的局部最优

### 里程碑 2：统一口径，重跑 Stata（76 个，"不同"降到约 50 个）

- [ ] 为 N 的计法、单侧 p 值的加倍、默认带宽、核函数的边界、HC0 与 HC1、GARCH 的平稳性约束等口径差异，在 StatsPAI 中增加与 Stata 一致的选项（41 个）
- [ ] 合成控制（`synth, nested`）、ARIMA、有限混合等 Stata 停在局部最优的例子，在 do-file 中用多组初值重跑，并在报告中同时列出两边的目标函数值（35 个）

### 里程碑 3：处理没有唯一答案的例子（50 个，"不同"只剩逐项说明的个例）

- [ ] 解不唯一或数值病态的例子改比可识别的量，`tools/compare.py` 新增"目标函数一致"一类（35 个）
- [ ] 查清尚未解决的 15 个：Clarke 第 9 章 lasso 的变量选择（8 个）、de Chaisemartin 和 D'Haultfœuille 第 8 章的非平衡面板（4 个）、交互固定效应的 EM 收敛（2 个）、wild bootstrap 置信区间（1 个）

### 里程碑 4：持续核对与扩展

- [ ] 逐项复查 191 个"接近"，把由收敛标准造成的差异收紧到"一致"
- [ ] 每次 StatsPAI 发布后重跑全部 49 本，更新本页的数字（CI 已对每本书运行 `tools/compare.py`）
- [ ] 把[待收录清单](#待收录清单)中的教材加入复现

## StatsPAI

[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) 是一个开源的
Python 计量经济学与因果推断工具包（MIT 许可，`pip install statspai`，
Python ≥ 3.10），由 Stanford REAP 团队开发和维护。它有三个设计目标：

1. **与 Stata、R 的常用命令对应。** `reghdfe`、`ivreg2`、`csdid`、`rdrobust`、
   `synth`、`fixest`、`did` 等命令的功能由统一的接口（`import statspai as sp`）
   提供，覆盖线性回归、工具变量、面板数据、双重差分、断点回归、合成控制、
   双重机器学习和匹配等方法。
2. **结构化的估计结果。** 每次估计返回一个包含系数、方差矩阵和诊断信息的结果对象；
   工具包还提供 MCP 服务器，便于其他程序（包括 AI 智能体）调用、诊断和制表。
3. **不依赖商业软件。** 运行时不需要 Stata 或 R 的许可证与会话。

本仓库是 StatsPAI 的外部检验：用已出版教材的例题检验它的数值结果，发现的差异
反馈给 StatsPAI 并修正。下表列出常用 Stata 命令与 StatsPAI 调用的对应关系：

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

每个章节脚本都在 StatsPAI 调用上方注明对应的 Stata 命令，并链接原书中相应的代码；
每本书的 README 列出章节目录和已知差异。脚本是
[jupytext](https://jupytext.readthedocs.io/) percent 格式的普通 Python 文件，
可以直接运行，也可以在 VS Code 或 Jupyter 中作为 notebook 打开；
`notebooks/` 中是已运行的版本。

## 一致性的核对方法

1. `stata/` 中的 do 文件在 Stata 18 中运行每个例题，并用两个辅助程序
   （[`tools/stata`](tools/stata)）导出每个系数、标准误、N 和检验统计量。
2. [`tools/compare.py`](tools/compare.py) 运行 Python 脚本，收集所有按例题命名的
   结果（如 `ex8_4`、`ex15_5_robust`），逐项与 Stata 的导出结果比较，并生成
   `parity/PARITY.md`。
3. 按最大相对误差把每个结果归入"一致""接近""不同"或"蒙特卡洛"四类（定义见上节）。
   每个非一致的结果都写明原因；代码不会为了得到一致的结果而调整。

Stata 的结果已提交到仓库，因此 [CI 工作流](.github/workflows/parity.yml) 无需
Stata，就能在每次推送时以及每周一次用最新版 StatsPAI 重新核对所有教材。
如果 StatsPAI 的新版本改变了任何一个数字，构建就会失败。

## 教材清单

"代码"一列给出教材配套代码所用的语言和链接；"免费在线"表示全书可免费在线阅读；
最后一列链接本仓库的复现，并给出与 Stata 一致的结果数和比较的结果总数。

- [入门与综合计量经济学](#入门与综合计量经济学)
- [因果推断与政策评估](#因果推断与政策评估)
- [微观计量与面板数据](#微观计量与面板数据)
- [时间序列与预测](#时间序列与预测)
- [金融计量经济学](#金融计量经济学)
- [经济学编程及相关教材](#经济学编程及相关教材)
- [待收录清单](#待收录清单)

### 入门与综合计量经济学

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | 数据：[Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) |  | [第 7 版：369 / 369](books/wooldridge-introductory-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | Python: [代码](https://github.com/danielbr2/U.FIE) | 是 | [285 / 285](books/heiss-using-python-intro-econometrics/) |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | R | 是 | [270 / 270](books/heiss-using-r-intro-econometrics/) |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) （Stock & Watson 配套） | Hanck, Arnold, Gerber, Schmelzer | R: [代码](https://github.com/mca91/EconometricsWithR) | 是 | [288 / 291](books/hanck-econometrics-with-r/) |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | Stata: [复现文件与数据](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) |  | [287 / 287](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) （Stock & Watson 配套，2026） | Doğan, Taşpınar | Python: [数据](https://github.com/osmdogan/datasets) | 是 | [356 / 368](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | R, Stata：配套资料 |  | [1,022 / 1,039](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) （对应 POE 第 4 版） | Colonescu | R: [数据](https://github.com/ccolonescu/PoEdata) | 是 | [226 / 228](books/colonescu-poe-with-r/) |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | Stata: [文件](https://www.stata.com/texts/s4poe5/) |  | [1,022 / 1,039](books/principles-of-econometrics/) |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | R, Stata, MATLAB: [程序](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [数据](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) |  | [752 / 757](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | R |  | [58 / 58](books/hansen-probability-statistics/) |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | R: [AER](https://cran.r-project.org/package=AER) |  | [139 / 141](books/kleiber-zeileis-applied-econometrics-with-r/) |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | Stata: [数据](https://www.stata-press.com/data/imeus2.html) |  | [357 / 366](books/baum-modern-econometrics-stata/) |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | Python, R, Stata: [代码](https://github.com/gabors-data-analysis/da_case_studies) |  | [385 / 393](books/bekes-kezdi-data-analysis/) |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | Python, R, Excel | 是 | [104 / 105](books/core-doing-economics/) |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | R: [网站](https://sites.google.com/view/microeconometricswithr/) |  | [136 / 138](books/adams-learning-microeconometrics-r/) |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata 版 2021) | Imai | R, Stata |  | [182 / 183](books/imai-quantitative-social-science/) |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (第 2 版, 2024) | 陈强 | Stata: [数据与程序](http://www.econometrics-stata.com/col.jsp?id=101) |  | [299 / 326](books/chen-econometrics-stata/) |

### 因果推断与政策评估

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Causal Inference: The Mixtape*](https://mixtape-1ed.netlify.app/) (2021) | Cunningham | Python, R, Stata: [代码与数据](https://github.com/scunning1975/mixtape) | 是 | [312 / 312](books/causal-inference-mixtape/) |
| [*Causal Inference: The Remix*](https://mixtape.scunning.com/) （*The Mixtape* 第 2 版，Yale University Press, 2026） | Cunningham | R, Stata：写在[各章正文](https://mixtape.scunning.com/)中；[数据](https://github.com/scunning1975/mixtape)（RD 一章另用 [causal-inference-class](https://github.com/scunning1975/causal-inference-class)） | 是（在线版仍在修订） |  |
| [*The Effect*](https://theeffectbook.net/) (2e, 2025) | Huntington-Klein | Python, R, Stata: [数据](https://github.com/NickCH-K/causaldata) | 是 | [141 / 142](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | Python: [代码](https://github.com/matheusfacure/python-causality-handbook) | 是 | [200 / 204](books/facure-brave-and-true/) |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | Python: [代码](https://github.com/matheusfacure/causal-inference-in-python-code) |  | [150 / 151](books/facure-causal-inference-in-python/) |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | Stata: [官方](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), Python, R, Stata: [社区版](https://github.com/vikjam/mostly-harmless-replication) |  | [1,376 / 1,379](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | Stata: [do 文件](https://www.masteringmetrics.com/resources/), [数据](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) |  | [425 / 427](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | Python, R, Stata, SAS: [代码与数据](https://miguelhernan.org/whatifbook) | 是 | [427 / 430](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | Python, R, Stata 代码：[2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | 是 | [288 / 365](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | Python, R: [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | 是 | [100 / 121](books/causalml-book/) |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | R: [代码](https://github.com/r-causal/causal-inference-in-R) | 是 | [139 / 146](books/barrett-causal-inference-in-r/) |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | R: [代码与数据](https://doi.org/10.7910/DVN/ZX3VEV) | 是 | [145 / 181](books/ding-first-course-causal-inference/) |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (2026 年 12 月出版) | de Chaisemartin, D'Haultfœuille | R, Stata：`ssc install cc_xd_didtextbook` |  | [75 / 93](books/de-chaisemartin-dhaultfoeuille-did/) |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | Python, R: [代码](https://github.com/jeremylhour/ml4econometrics) |  | [56 / 62](books/gaillac-lhour-ml-econometrics/) |

### 微观计量与面板数据

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 共 2 卷) | Cameron, Trivedi | Stata: [do 文件与数据](https://www.stata-press.com/data/mus2.html) |  | [864 / 908](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | Stata: [数据](https://www.stata.com/texts/eacsap/), [UCLA 例题](https://stats.oarc.ucla.edu/stata/examples/eacspd/) |  | [121 / 122](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | Stata: [程序](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) |  | [497 / 508](books/cameron-trivedi-microeconometrics-mma/) |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | R: [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) |  | [124 / 129](books/croissant-millo-panel-data-r/) |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | Stata：SPost13 |  | [388 / 405](books/long-freese-categorical-dependent-variables/) |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | Stata: [数据](https://www.stata-press.com/data/mlmus4.html) |  | [171 / 194](books/rabe-hesketh-skrondal-multilevel/) |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | Stata: [数据](https://www.stata-press.com/data/ivrm2.html) |  | [219 / 224](books/mitchell-interpreting-regression-models/) |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | Python, R, Stata: [代码与数据](https://www.damianclarke.net/books/microeconometrics/) |  | [174 / 223](books/clarke-applied-microeconometrics/) |
| *Microeconometrics with R* (2025) | Croissant | R: [micsr](https://cran.r-project.org/package=micsr), [全书源文件](https://github.com/ycroissant/micsr_book) |  | [285 / 293](books/croissant-microeconometrics-with-r/) |

### 时间序列与预测

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | R: [fpp3](https://github.com/robjhyndman/fpp3) · Python | 是 | [114 / 119](books/hyndman-fpp-pythonic/) |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | R: [astsa](https://github.com/nickpoison/astsa) |  | [82 / 84](books/shumway-stoffer-time-series/) |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | Stata: [数据](https://www.stata-press.com/data/itsus1r.html) |  | [329 / 335](books/becketti-time-series-stata/) |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | R |  |  |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | Python, R, MATLAB: [代码与数据](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) |  | [183 / 183](books/paccagnini-macroeconometrics/) |

### 金融计量经济学

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | Python, R, Stata, EViews 指南 |  | [120 / 127](books/brooks-econometrics-for-finance/) |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | Python, R: [代码](https://github.com/tidy-finance/website) | 是 |  |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | R |  | [106 / 122](books/ruppert-matteson-sdafe/) |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | R |  | [86 / 105](books/tsay-financial-data-r/) |

### 经济学编程及相关教材

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | Python: [代码](https://github.com/bashtage/python-introduction) | 是 |  |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | Python | 是 | [99 / 102](books/turrell-coding-for-economists/) |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | Python, Julia | 是 |  |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | Python, R: [ISLP](https://github.com/intro-stat-learning/ISLP) | 是 | [89 / 90](books/islp-statistical-learning/) |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | R, Stan | 是 |  |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | Python: [代码](https://github.com/gdsbook/book) | 是 | [29 / 41](books/rey-geographic-data-science/) |

### 首批复现的十本教材：代码与数据来源

本仓库最先复现的十本教材都有作者或出版社发布的代码和数据，来源如下。

| # | 教材 | 官方代码 | 数据 | 主要方法 |
|:-:|---|---|---|---|
| 1 | [Angrist, Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | Stata: [每张表一个 do 文件包](https://www.masteringmetrics.com/resources/) | [全部数据](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | 随机试验、回归、IV、RD、DiD |
| 2 | [Angrist, Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | Stata: [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive) · Python, R, Stata: [社区版](https://github.com/vikjam/mostly-harmless-replication) | 随代码提供（.dta） | 匹配、2SLS、稳健与聚类标准误、RD、DiD |
| 3 | [Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD* (2020, 2024)](books/practical-introduction-rd/) | Python, R, Stata: [Foundations](https://github.com/rdpackages-replication/CIT_2020_CUP) · [Extensions](https://github.com/rdpackages-replication/CIT_2024_CUP) | 随代码提供（.dta / .csv） | rdrobust、rddensity、rdplot、局部随机化 |
| 4 | [Hill, Griffiths, Lim, *Principles of Econometrics* 5e（Adkins, Hill, *Using Stata for POE5*）](books/principles-of-econometrics/) | Stata: [全部 do 文件](https://www.stata.com/texts/s4poe5/s4poe5_dofiles.zip) | [全部 Stata 数据](https://www.stata.com/texts/s4poe5/s4poe5_statadata.zip) | OLS、ARCH/GARCH、VAR/VEC、单位根、面板、受限因变量 |
| 5 | [Cameron, Trivedi, *Microeconometrics Using Stata* 2e (2022)](books/microeconometrics-using-stata/) | Stata: [mus2.zip](https://www.stata-press.com/data/mus2/mus2.zip)（do 文件与数据） | 随代码提供 | 计数模型、分位数回归、非线性面板、GMM、bootstrap、lasso |
| 6 | [Hernán, Robins, *Causal Inference: What If* (2020)](books/causal-inference-what-if/) | [Stata](https://miguelhernan.org/s/stata_part2.zip) · [R](https://miguelhernan.org/s/Rcode_WhatIf_part2.zip) · [Python](https://github.com/jrfiedler/causal_inference_python_code) · R, Stata: [Murray 版](https://remlapmot.github.io/cibookex-r/) | [nhefs.dta](https://miguelhernan.org/s/nhefs.dta) | IPW、g-formula、倾向得分、IV、g-estimation、生存分析 |
| 7 | [Stock, Watson, *Introduction to Econometrics* 4e (2019)](books/stock-watson-introduction-to-econometrics/) | Stata: [复现文件](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) · R: [*Econometrics with R*](https://www.econometrics-with-r.org/) | 同一页面 | HAC 标准误、面板、IV、时间序列 |
| 8 | [Huntington-Klein, *The Effect* 2e (2025)](books/the-effect/) | Python, R, Stata：写在[各章正文](https://theeffectbook.net/)中 | [causaldata](https://github.com/NickCH-K/causaldata) | 匹配、DiD、事件研究、固定效应、合成控制 |
| 9 | [Hansen, *Econometrics* (2022)](books/hansen-econometrics/) | R, Stata, MATLAB: [全部程序](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip) | [全部数据](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | GMM、bootstrap、非参数、门限模型 |
| 10 | [Wooldridge, *Econometric Analysis of Cross Section and Panel Data* 2e (2010)](books/wooldridge-cross-section-panel/) | Stata: [UCLA OARC 例题](https://stats.oarc.ucla.edu/stata/examples/eacspd/)（部分章节） | [Stata 数据](https://www.stata.com/texts/eacsap/) | Wooldridge 初级教材的研究生续篇 |

### 待收录清单

以下教材暂未找到公开可下载的代码，找到后移入上面的清单（核对于 2026 年 10 月）。
如果你知道代码链接，欢迎提 issue 或 PR。

| 书名 | 作者 | 出版 | 现状 |
|---|---|---|---|
| 《计量经济学》（第六版） | 李子奈、潘文卿 | 高等教育出版社, 2024 | 未找到公开下载页 |
| 《基于设计的计量经济学》（第二版） | 赵西亮 | 北京大学出版社, 2026 | 未找到公开下载页 |
| 《因果推断计量经济学》 | 徐小君、蓝嘉俊 | 清华大学出版社, 2025 | 注明有教学资料，未见代码 |
| 《计量经济学》（第八版） | 潘省初、周凌瑶 | 中国人民大学出版社, 2025 | 上机用 EViews，未找到公开下载页 |
| 《计量经济学：使用 Python》 | 朱顺泉、杨炳铎 | 机械工业出版社, 2025 | Python 代码与数据仅向任课教师提供 |
| 《因果推断导论》（中译本） | Imbens, Rubin | 格致出版社, 2025 | 未找到配套代码 |
| 《微观计量经济学》 | 金江 | 北京大学出版社, 2024 | 未找到公开下载页 |
| 《宏观计量经济学》 | 郑挺国 | 北京大学出版社, 2026 | 未找到公开下载页 |
| 《空间计量经济学：理论与 Stata 应用》 | 姜磊 | 复旦大学出版社, 2026 | 未找到公开下载页 |

## 快速开始

```bash
git clone https://github.com/brycewang-stanford/awesome-econometric-books-with-code.git
cd awesome-econometric-books-with-code
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Python ≥ 3.10

# 运行一章
.venv/bin/python books/wooldridge-introductory-econometrics/ch15_iv_2sls.py

# 把整本书重新与 Stata 核对一遍
.venv/bin/python tools/compare.py books/wooldridge-introductory-econometrics

# 生成 notebook
.venv/bin/python tools/build_notebooks.py books/wooldridge-introductory-econometrics

# 下载原书自带的代码，放进各书的 original/（不带参数则下载全部）
.venv/bin/python tools/fetch_original.py books/causal-inference-what-if
```

## 仓库结构

```text
books/<book>/
├── README.md          章节目录、Stata → StatsPAI 命令对照、已知差异
├── chNN_<topic>.py    每章一个 StatsPAI 脚本（jupytext percent 格式）
├── notebooks/         同一批脚本的运行结果
├── stata/chNN.do      Stata 参照运行
├── original/          原书自带的代码（由 fetch_original.py 下载，版权归原作者）
└── parity/            Stata 导出的数字和 PARITY.md
tools/
├── compare.py         StatsPAI 与 Stata 逐例比较
├── build_notebooks.py 脚本 → 已运行的 notebook
├── fetch_original.py  把原书代码下载到各书的 original/
└── stata/             pex / psc：把 Stata 估计结果导出为 CSV
```

## 参与贡献

欢迎为清单补充新教材，或为某本书编写新的 StatsPAI 章节，详见
[CONTRIBUTING.md](CONTRIBUTING.md)。如果发现 StatsPAI 算错了某个数字，
请到 [StatsPAI](https://github.com/brycewang-stanford/StatsPAI/issues)
提交 issue，并附上最小复现示例。

## 引用

如果本仓库对你的研究或教学有帮助，请按如下格式引用：

```bibtex
@misc{wang2026econbooks,
  author       = {Wang, Bryce},
  title        = {Econometrics Textbooks with Code: Replications in {StatsPAI} Checked against {Stata}},
  year         = {2026},
  howpublished = {\url{https://github.com/brycewang-stanford/awesome-econometric-books-with-code}},
  note         = {Stanford REAP}
}
```

使用 StatsPAI 时，请同时引用 [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
仓库中给出的文献。

## 许可

代码采用 [MIT](LICENSE) 许可。各教材版权归其作者和出版社所有；本仓库不复制
任何教材正文，只包含在公开数据上重跑书中例题的代码。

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
