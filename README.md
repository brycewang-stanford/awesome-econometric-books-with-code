<p align="center"><a href="README_EN.md">English</a> · <b>简体中文</b></p>

<p align="center"><a href="https://brycewang-stanford.github.io/awesome-econometric-books-with-code/?lang=zh"><img src="images/banner-zh.jpg" alt="100 本主流计量教材，数据＋代码全部免费；第一本是我们自己写的，书本身也免费" width="100%"></a></p>

# 计量经济学教材及其代码：StatsPAI 复现与 Stata 核对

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

<sub><strong>Stanford REAP × StatsPAI</strong> · 由 Stanford REAP 团队开发与维护</sub>

</div>

<p align="center"><b><a href="https://brycewang-stanford.github.io/awesome-econometric-books-with-code/?lang=zh">🔎 找你的教材：输入书名，直达代码</a></b><br>
<sub>100 本主流计量教材，数据和代码免费分享。每本都有 Stata 和 Python，50 多本还带 R。<br>第一本是我们自己写的，<b>连书本身也免费</b>。</sub></p>

<table align="center">
  <tr>
    <td width="150"><a href="books/causal-inference-with-ai-agents/"><img src="books/causal-inference-with-ai-agents/cover-zh.jpg" alt="《用 AI 智能体做因果推断》封面" width="140"></a></td>
    <td>
      <b>第一本：我们自己写的教材</b><br>
      <b>《用 AI 智能体做因果推断》</b>，Bryce Wang、Scott Rozelle 著<br>
      来自<b>斯坦福大学农村教育行动计划（REAP）团队</b><br><br>
      <b>🎁 不仅数据和代码免费，书本身也免费：</b>全书 37 章，中英双语，在线阅读，PDF 和 EPUB 直接下载。<br>
      方法配有 Python、Stata 和 R 代码。<br><br>
      <b><a href="https://brycewang-stanford.github.io/statspai-book/zh/">在线阅读</a> · <a href="books/causal-inference-with-ai-agents/">代码和数据</a> · <a href="https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents-zh.pdf">免费 PDF</a> · <a href="https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents-zh.epub">免费 EPUB</a></b>
    </td>
  </tr>
</table>

本仓库包含两部分内容。第一部分是一份计量经济学教材清单，收录 105 本提供
**Python、R、Stata 等语言** 代码的教材，其中 101 本在本仓库有对应的目录，第一本是我们自己写的。第二部分是其中 99 本教材的
Python 复现：每本书的例题都用
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) 重新计算，并与
Stata 18 的输出逐个数字比较，比较对象包括系数、标准误、检验统计量和样本量 N。
另有 1 本教材（Khandker 等，*Handbook on Impact Evaluation*）的复现代码已写好，数据须在世界银行网站同意使用条款后下载，尚未与 Stata 核对，见[教材清单](#教材清单)。

<p align="center"><a href="#复现结果"><img src="images/covers-wall.jpg" alt="我们自己的教材和本仓库复现的 99 本教材的封面" width="760"></a></p>
<p align="center"><sub>第一本是斯坦福大学 REAP 团队自己写的教材，其余 99 本是本仓库复现的教材。点击图片查看各书的复现结果。</sub></p>

计量经济学教学以 Stata 和 R 为主。本仓库检验的问题是：用 Python 完整地重做
一本教材，能否得到与原书相同的数值结果。在已完成核对的 99 本教材的
19,785 个比较结果中，
19,530 个（98.7%）与参照的相对误差不超过 10⁻⁴。参照是 Stata 18；有 44 个结果因为
Stata 命令有错、没有到达最优值，或定义与原书的 R 代码不同，改用 R，理由写在各书的报告里。
另有 227 个模拟结果在蒙特卡洛误差范围内一致，16 个结果的解不唯一但到达同一最优值。
其余 12 个中有 11 个的相对误差不超过 10⁻²，1 个略高于 10⁻²，原因见[路线图](#路线图)。

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge 例 15.1。Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

按方法对照着读：先看我们的教材[《用 AI 智能体做因果推断》](https://brycewang-stanford.github.io/statspai-book/zh/)的一章，再看经典教材的例题在 Python 里怎么算、与 Stata 差多少。

| 方法 | 在线教材 | 本仓库复现的教材 |
|---|---|---|
| 随机试验 | [第 4 章](https://brycewang-stanford.github.io/statspai-book/zh/04-potential-outcomes.html)、[第 5 章](https://brycewang-stanford.github.io/statspai-book/zh/05-randomized-experiments.html)、[第 7 章](https://brycewang-stanford.github.io/statspai-book/zh/07-cluster-block-power.html) | [Gerber and Green](books/gerber-green-field-experiments/)、[Imbens and Rubin](books/imbens-rubin-causal-inference/) |
| 因果图与偏误 | [第 11 章](https://brycewang-stanford.github.io/statspai-book/zh/11-causal-graphs.html)、[第 12 章](https://brycewang-stanford.github.io/statspai-book/zh/12-bias.html) | [Cunningham](books/causal-inference-mixtape/)、[Molak](books/molak-causal-discovery-python/) |
| 匹配与倾向得分 | [第 15 章](https://brycewang-stanford.github.io/statspai-book/zh/15-propensity-score.html) | [Guo and Fraser](books/guo-fraser-propensity-score/)、[Rosenbaum](books/rosenbaum-design-observational-studies/) |
| 双重稳健与目标学习 | [第 16 章](https://brycewang-stanford.github.io/statspai-book/zh/16-doubly-robust.html) | [*Targeted Learning in R*](books/tlverse-targeted-learning/)、[Ding](books/ding-first-course-causal-inference/) |
| 双重机器学习与异质性效应 | [第 17 章](https://brycewang-stanford.github.io/statspai-book/zh/17-double-ml.html)、[第 18 章](https://brycewang-stanford.github.io/statspai-book/zh/18-heterogeneous-effects.html) | [*Applied Causal Inference Powered by ML and AI*](books/causalml-book/)、[Facure](books/facure-causal-inference-in-python/) |
| 工具变量 | [第 20 章](https://brycewang-stanford.github.io/statspai-book/zh/20-instrumental-variables.html) | [Angrist and Pischke](books/mostly-harmless-econometrics/)、[Wooldridge](books/wooldridge-introductory-econometrics/) |
| 断点回归 | [第 21 章](https://brycewang-stanford.github.io/statspai-book/zh/21-regression-discontinuity.html) | [Cattaneo, Idrobo and Titiunik](books/practical-introduction-rd/)、[Huntington-Klein](books/the-effect/) |
| 面板数据与固定效应 | [第 22 章](https://brycewang-stanford.github.io/statspai-book/zh/22-panel-data.html) | [Baltagi](books/baltagi-panel-data/)、[Wooldridge (panel)](books/wooldridge-cross-section-panel/) |
| 双重差分 | [第 23 章](https://brycewang-stanford.github.io/statspai-book/zh/23-difference-in-differences.html)、[第 24 章](https://brycewang-stanford.github.io/statspai-book/zh/24-staggered-did.html) | [de Chaisemartin and D'Haultfœuille](books/de-chaisemartin-dhaultfoeuille-did/)、[Cunningham](books/causal-inference-mixtape/) |
| 合成控制 | [第 25 章](https://brycewang-stanford.github.io/statspai-book/zh/25-synthetic-control.html) | [Cunningham](books/causal-inference-mixtape/)、[Facure](books/facure-causal-inference-in-python/) |
| g 方法与生存分析 | [第 26 章](https://brycewang-stanford.github.io/statspai-book/zh/26-g-methods.html)、[第 27 章](https://brycewang-stanford.github.io/statspai-book/zh/27-survival.html) | [Hernán and Robins](books/causal-inference-what-if/)、[Barrett et al.](books/barrett-causal-inference-in-r/) |
| 中介分析 | [第 28 章](https://brycewang-stanford.github.io/statspai-book/zh/28-mediation.html) | [Wodtke and Zhou](books/wodtke-zhou-causal-mediation/) |

## 目录

- [复现结果](#复现结果)
- [路线图](#路线图)
- [StatsPAI](#statspai)
- [一致性的核对方法](#一致性的核对方法)
- [教材清单](#教材清单)
- [快速开始](#快速开始)
- [仓库结构](#仓库结构)
- [引用](#引用)

## 复现结果

下表按教材类别列出每本书与 Stata 18 的比较结果。各列的含义如下：

- **一致**：最大相对误差不超过 10⁻⁴，即 `.dta` 数据浮点存储的精度（多数结果在 10⁻¹⁰ 以内）；
- **接近**：最大相对误差不超过 10⁻²；
- **不同**：最大相对误差大于 10⁻²；
- **蒙特卡洛**：两边都是模拟结果（例如置换检验的 p 值），二者之差在三倍蒙特卡洛标准误以内；
- **同一最优**：估计量没有唯一解，两边停在不同的解上，但目标函数值一致（误差不超过 10⁻⁴）。

参照不一定是 Stata 命令的默认运行结果。Stata 默认停在较差的局部最优，或 MCMC 链不收敛时，do 文件改用
多组初值、更严的收敛标准或自己写的程序；Stata 命令本身有错，或定义与原书的 R 代码不同时，
改与 R 比较（16 个结果，脚本在各书的 `r/` 目录）。每一处都在 do 文件和报告中注明。

"不同"并不等于 StatsPAI 算错。常见原因包括：Stata 的优化算法在默认收敛标准下提前停止
（如 `arima`、`arch`、`synth`），估计量没有唯一解（如分位数回归、合成控制的权重），
以及 StatsPAI 本身的错误。每一项的原因都写在该书的 `parity/PARITY.md` 中。

| 教材 | 比较数 | 一致 | 接近 | 不同 | 蒙特卡洛 | 同一最优 |
|---|--:|--:|--:|--:|--:|--:|
| ***我们自己的教材（斯坦福大学 REAP 团队）*** | | | | | | |
| [Wang and Rozelle, *Causal Inference with AI Agents* (2026)](books/causal-inference-with-ai-agents/) | 不计入 | – | – | – | – | – |
| ***入门与综合计量经济学*** | | | | | | |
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
| [陈强，《计量经济学及 Stata 应用》，第 2 版（2024）](books/chen-econometrics-stata/) | 326 | 325 | 0 | 0 | – | 1 |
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
| ***因果推断与政策评估*** | | | | | | |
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
| ***微观计量与面板数据*** | | | | | | |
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
| ***时间序列与预测*** | | | | | | |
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
| ***金融计量经济学*** | | | | | | |
| [Brooks, *Introductory Econometrics for Finance*, 4th ed. (2019)](books/brooks-econometrics-for-finance/) | 129 | 129 | 0 | 0 | – | – |
| [Ruppert and Matteson, *Statistics and Data Analysis for Financial Engineering*, 2nd ed. (2015)](books/ruppert-matteson-sdafe/) | 140 | 140 | 0 | 0 | – | – |
| [Tsay, *An Introduction to Analysis of Financial Data with R* (2012)](books/tsay-financial-data-r/) | 133 | 133 | 0 | 0 | – | – |
| [Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R*, 2nd ed.](books/pfaff-financial-risk-modelling/) | 72 | 71 | 1 | 0 | – | – |
| [Zivot, *Introduction to Computational Finance and Financial Econometrics with R*](books/zivot-computational-finance/) | 96 | 96 | 0 | 0 | – | – |
| [Daníelsson, *Financial Risk Forecasting* (2011)](books/danielsson-financial-risk-forecasting/) | 55 | 55 | 0 | 0 | – | – |
| ***经济学编程及相关教材*** | | | | | | |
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
| **合计（99 本）** | **19,785** | **19,530** | **11** | **1** | **227** | **16** |

我们自己的教材在正文里并排给出 Python、Stata 和 R 的代码与输出，不计入上表的合计。

其余每本书的目录下有逐章的 Python 脚本、已运行的 notebook、对应的 Stata do 文件、
原书自带的代码（`original/`）和完整的一致性报告（`parity/PARITY.md`）。

### 数据须手动获取、暂时跳过的部分

下列教材或章节的数据不能自动下载：有的要注册账号或同意使用条款后手动下载，有的不公开。
这些部分暂时跳过，不计入上表；标"可手动下载"的，数据放入该书 README 写明的缓存目录后即可补跑。

| 教材 | 跳过的内容 | 数据 | 获取方式 |
|---|---|---|---|
| [Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (2010)](books/khandker-impact-evaluation-handbook/) | 全书（第 12–16 章）；代码和 do 文件已写好 | 世界银行微观数据库 study 436 的孟加拉国小额信贷数据 | 可手动下载：登录并同意使用条款 |
| [Jones, Rice, Bago d’Uva and Balia, *Applied Health Economics* (2012)](books/jones-applied-health-economics/) | 第 4 章、第 11 章 | SHARE、欧洲共同体住户面板（ECHP） | 可手动下载：须注册为数据用户 |
| [Baltagi, *Econometric Analysis of Panel Data* (2021)](books/baltagi-panel-data/) | 表 5.8、7.4、8.6–8.7、11.1–11.2 | OECD 失业面板、对外援助数据、民主面板、劳动参与数据 | 表 11.1–11.2 可手动下载（openICPSR 登录）；其余没有公开副本 |
| [Verbeek, *A Guide to Modern Econometrics* (2017)](books/verbeek-modern-econometrics/) | 只在第 5 版出现的 12 个数据集（`capm5`、`madoff` 等）的例题 | Wiley 第 5 版配套数据 | 可手动下载：须 Wiley 教师账号 |
| [Angrist and Pischke, *Mastering 'Metrics* (2014)](books/mastering-metrics/) | 第 2 章；表 1.5–1.6、3.1–3.2 | Oregon 医疗保险实验；Dale–Krueger 升学数据；KIPP 抽签数据 | 表 1.5–1.6 可手动下载（NBER 登录）；其余不公开 |
| [Angrist and Pischke, *Mostly Harmless Econometrics* (2009)](books/mostly-harmless-econometrics/) | 表 3.2.1、3.3.1、4.1.3、4.4.2–4.4.3、4.6.1、5.2.3 | NLSY；只有 SAS 格式的人口普查摘录；失效链接 | 不公开或无法取得 |
| [Adams, *Learning Microeconometrics with R* (2021)](books/adams-learning-microeconometrics-r/) | 第 3、6、7 章中的部分例题 | Dominick's 扫描数据、NFL 逐场数据、储蓄实验 | 不公开 |
| [Gaillac and L'Hour, *Machine Learning for Econometrics* (2025)](books/gaillac-lhour-ml-econometrics/) | 第 6 章 Nevo 谷物需求、第 9 章 JTPA | Nevo 数据、`jtpa2.dta` | 不公开 |

尚未建立目录的 *Tidy Finance* 和 Bali、Engle、Murray 的 *Empirical Asset Pricing* 主要使用 WRDS 的 CRSP 和 Compustat 数据（须订阅），暂不复现。

## 路线图

截至 2026 年 12 月（StatsPAI 1.64.0），99 本教材的 19,785 个比较结果中"一致" 19,530 个（98.7%），
蒙特卡洛 227 个，"同一最优" 16 个，"接近" 11 个，"不同" 1 个（"不同"在 StatsPAI 1.48.0 时为 188 个，1.62.0 时为 32 个）。
剩下的 12 个"接近"和"不同"按原因分为三类，目前没有一个可归因于 StatsPAI 的已知错误：

| 原因 | 个数 | 例子 | 说明 |
|---|--:|---|---|
| 解不唯一，或舍入决定结果 | 5 | 分位数回归有多个解（Mostly Harmless 第 7 章 2 个，Clarke 第 8 章 1 个）；合成双重差分的权重并列、`did_multiplegt_stat` 的高次多项式（de Chaisemartin 和 D'Haultfœuille 第 4、8 章，各 1 个） | 分位数回归两边的目标函数值相同；后两个例子改变单位的编号，Stata 自己的结果也会变。唯一的"不同"属于这一类 |
| 参照含模拟误差 | 3 | Hansen 第 26 章的多项 probit（2 个）；de Chaisemartin 和 D'Haultfœuille 第 6 章的 sup-t 临界值 | Stata 用模拟计算概率，StatsPAI 用数值积分；临界值两边都是模拟 |
| 似然平坦或有多个极大值 | 4 | Cameron 和 Trivedi 第 18、19 章的嵌套 logit 与截尾回归的标准误；Kleiber 和 Zeileis 第 6 章、Pfaff 第 13 章的 ARIMA | 已试过多组初值和更严的收敛标准 |

### 已完成（2026 年 12 月）

- [x] StatsPAI 1.49–1.62 修复了原有 47 个错误或缺少的功能中的大部分，并增加了与 Stata 一致的选项；各书脚本已改用这些选项
- [x] Stata 停在局部最优的例子，do 文件改用多组初值或更严的收敛标准重跑
- [x] Stata 命令有错或定义不同的例子，改与 R 比较（`tools/compare.py` 的 `PARITY_REF`）
- [x] 解不唯一的例子，改为比较目标函数值（`PARITY_OBJECTIVE`，记为"同一最优"）；没有有限估计值的系数不参加比较，并在报告中注明
- [x] 按构造为零的量，用事先声明的尺度比较（`PARITY_ZERO`）
- [x] 原先原因不明的 8 个（Clarke 第 9 章的 lasso）已查明并解决
- [x] StatsPAI 1.63.0：`sp.gee` 的非结构化相关矩阵按时间对齐；因子分析的 Heywood 下界可设（`lower=`）；随机化推断的 p 值可按 Stata 的规则计算（`pvalue="doubled"`），断点回归一书的这些 p 值改回与 Stata 比较
- [x] StatsPAI 1.64.0：`sp.arima` 能找到以前漏掉的较高极大值，Brooks 第 11 章的 3 个差异随之消失；`sp.logit`、`sp.probit` 完整执行 Stata 的完全预测规则，一个变量完全分离结果时直接报错；`sp.regress` 对高度相关的变量按 R 或 Stata 的规则取舍
- [x] 逐项复查了原有的 154 个"接近"，其中 143 个已收紧到"一致"
- [x] Clarke 第 9 章含 420 个控制变量的回归改用 `collinear="stata"`，剔除的变量与 Stata 相同

### 接下来

- [ ] 每次 StatsPAI 发布后重跑全部 99 本，更新本页的数字（CI 已对每本书运行 `tools/compare.py`）
- [ ] 手动下载数据后补跑[暂时跳过的部分](#数据须手动获取暂时跳过的部分)（Khandker 全书，Jones、Baltagi、Verbeek、Mastering 'Metrics 的部分章节）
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
标为“⏸ 代码已写好，待手动下载数据”的 Khandker、Koolwal 和 Samad 的 *Handbook on Impact Evaluation*
已有 StatsPAI 复现和 Stata do 文件，但该书数据须在世界银行微观数据网站同意使用条款后下载，
因此尚未与 Stata 核对；下载和核对步骤见[该书目录](books/khandker-impact-evaluation-handbook/)的 README。

- [我们自己的教材（斯坦福大学 REAP 团队）](#我们自己的教材斯坦福大学-reap-团队)
- [入门与综合计量经济学](#入门与综合计量经济学)
- [因果推断与政策评估](#因果推断与政策评估)
- [微观计量与面板数据](#微观计量与面板数据)
- [时间序列与预测](#时间序列与预测)
- [金融计量经济学](#金融计量经济学)
- [经济学编程及相关教材](#经济学编程及相关教材)
- [待收录清单](#待收录清单)

### 我们自己的教材（斯坦福大学 REAP 团队）

| 书名 | 作者 | 代码 | 免费在线 | 本仓库目录 |
|---|---|---|:-:|:-:|
| [*Causal Inference with AI Agents*](https://brycewang-stanford.github.io/statspai-book/)（[中文版《用 AI 智能体做因果推断》](https://brycewang-stanford.github.io/statspai-book/zh/)，2026） | Bryce Wang, Scott Rozelle（Stanford REAP） | [Python、Stata、R](https://github.com/brycewang-stanford/statspai-book) | 是 | [代码、数据和 notebook](books/causal-inference-with-ai-agents/) |

### 入门与综合计量经济学

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | 数据：[Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) |  | [第 7 版：369 / 369](books/wooldridge-introductory-econometrics/) |
| [*Using Julia for Introductory Econometrics*](https://urfie.net/downloads/PDF/UJfIE_web.pdf) (2023) | Heiss, Brunner | [作者的 Julia 脚本，使用 WooldridgeDatasets 数据包](https://github.com/danielbr2/U.FIE/tree/main/Julia) | 是 | [260 / 260](books/heiss-using-julia-intro-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | Python: [代码](https://github.com/danielbr2/U.FIE) | 是 | [286 / 286](books/heiss-using-python-intro-econometrics/) |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | R | 是 | [275 / 275](books/heiss-using-r-intro-econometrics/) |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) （Stock & Watson 配套） | Hanck, Arnold, Gerber, Schmelzer | R: [代码](https://github.com/mca91/EconometricsWithR) | 是 | [288 / 291](books/hanck-econometrics-with-r/) |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | Stata: [复现文件与数据](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) |  | [287 / 287](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) （Stock & Watson 配套，2026） | Doğan, Taşpınar | Python: [数据](https://github.com/osmdogan/datasets) | 是 | [358 / 368](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | R, Stata：配套资料 |  | [1,040 / 1,049](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) （对应 POE 第 4 版） | Colonescu | R: [数据](https://github.com/ccolonescu/PoEdata) | 是 | [230 / 230](books/colonescu-poe-with-r/) |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | Stata: [文件](https://www.stata.com/texts/s4poe5/) |  | [1,040 / 1,049](books/principles-of-econometrics/) |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | R, Stata, MATLAB: [程序](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [数据](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) |  | [754 / 759](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | R |  | [58 / 58](books/hansen-probability-statistics/) |
| [*Maximum Likelihood Estimation with Stata*](https://www.stata-press.com/data/ml5.html) (5e) | Gould, Pitblado, Poi | [出版社的 Stata 程序与数据（ZIP）](https://www.stata-press.com/data/ml5/ml5.zip) |  | [30 / 30](books/gould-ml-stata/) |
| [*Generalized Linear Models and Extensions*](https://www.stata-press.com/data/glmext4.html) (4e) | Hardin, Hilbe | [出版社的 Stata 程序与数据（ZIP）](https://www.stata-press.com/data/hh4/glme4.zip) |  | [177 / 180](books/hardin-hilbe-glm/) |
| [*Introduction to Bayesian Econometrics: A GUIded Toolkit using R*](https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/) | Ramírez-Hassan | [配套 R 程序、模拟数据（DataSim）和实证数据（DataApp）](https://github.com/besmarter/BSTApp) | 是 | [60 / 75](books/ramirez-hassan-bayesian-econometrics/) |
| [*Applied Nonparametric Econometrics*](https://www.the-smooth-operators.com/replication) (2015) | Henderson, Parmeter | [作者的分章 R 脚本与应用数据，含房价案例](https://www.the-smooth-operators.com/replication) |  | [68 / 69](books/henderson-parmeter-nonparametric/) |
| [*Bayesian Analysis with Stata*](https://www.stata-press.com/data/bas.html) | Thompson | [出版社的 Stata 程序与数据（ZIP）](https://www.stata-press.com/data/bas/bas.zip) |  | [41 / 53](books/thompson-bayesian-stata/) |
| [*Analysis of Economics Data: An Introduction to Econometrics*](https://cameron.econ.ucdavis.edu/aed/aeddata.html) (2022) | A. Colin Cameron | [作者数据](https://cameron.econ.ucdavis.edu/aed/aeddata.html), [R 脚本](https://cameron.econ.ucdavis.edu/aed/aedRprograms.html), [Stata 与 Gretl 程序](https://cameron.econ.ucdavis.edu/aed/aedprograms.html) |  | [359 / 362](books/cameron-analysis-economics-data/) |
| [*Econometric Analysis*](https://pages.stern.nyu.edu/~wgreene/Text/Frame1.htm) (8e, 2018) | Greene | [作者按表整理的数据](https://pages.stern.nyu.edu/~wgreene/Text/Edition7/tablelist8new.htm) · [Negash 的部分 R 复现](https://solomonegash.com/econometrics/greene8/) |  | [183 / 185](books/greene-econometric-analysis/) |
| [*A Guide to Modern Econometrics*](https://www.wiley.com/en-us/a-guide-to-modern-econometrics-5th-edition-p-9781119401155) (5e, 2017) | Verbeek | [Wiley 分章数据（需教师账号）](https://bcs.wiley.com/he-bcs/Books?action=resource&bcsId=10946&itemId=1119148650&resourceId=43281) · [Negash 的 R 与 Stata 复现](https://solomonegash.com/econometrics/verbeek5/) |  | [125 / 126](books/verbeek-modern-econometrics/) |
| [*Econometrics*](https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics) (2000) | Hayashi | [作者的习题数据](https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics) · [Lachlan Deer 的 hayashir：R 复现与数据](https://github.com/lachlandeer/hayashir) |  | [112 / 112](books/hayashi-econometrics/) |
| [*Bayesian Econometric Methods*](https://web.ics.purdue.edu/~jltobias/bayesmethods.html) (2e, 2019) | Chan, Koop, Poirier, Tobias | [作者的 MATLAB 习题程序、数据与依赖函数](https://web.ics.purdue.edu/~jltobias/bayesmethods.html) |  | [29 / 39](books/chan-koop-bayesian-methods/) |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | R: [AER](https://cran.r-project.org/package=AER) |  | [144 / 147](books/kleiber-zeileis-applied-econometrics-with-r/) |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | Stata: [数据](https://www.stata-press.com/data/imeus2.html) |  | [368 / 369](books/baum-modern-econometrics-stata/) |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | Python, R, Stata: [代码](https://github.com/gabors-data-analysis/da_case_studies) |  | [395 / 396](books/bekes-kezdi-data-analysis/) |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | Python, R, Excel | 是 | [105 / 105](books/core-doing-economics/) |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | R: [网站](https://sites.google.com/view/microeconometricswithr/) |  | [136 / 138](books/adams-learning-microeconometrics-r/) |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata 版 2021) | Imai | R, Stata |  | [183 / 183](books/imai-quantitative-social-science/) |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (第 2 版, 2024) | 陈强 | Stata: [数据与程序](http://www.econometrics-stata.com/col.jsp?id=101) |  | [308 / 326](books/chen-econometrics-stata/) |

### 因果推断与政策评估

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Methods Matter: Improving Causal Inference in Educational and Social Science Research*](https://stats.oarc.ucla.edu/other/examples/methods-matter/) | Murnane, Willett | [UCLA 分章索引：Stata 与 SAS 示例，以及经作者授权分发的数据](https://stats.oarc.ucla.edu/other/examples/methods-matter/) |  | [188 / 188](books/murnane-willett-methods-matter/) |
| [*Field Experiments: Design, Analysis, and Interpretation*](https://isps.yale.edu/field-experiments-design-analysis-and-interpretation) (2012) | Gerber, Green | [耶鲁 Dataverse：按书中例题整理的 R 脚本与数据](https://doi.org/10.60600/YU/VUH8KD) |  | [81 / 92](books/gerber-green-field-experiments/) |
| [*An Introduction to the Theory of Observational Studies*](https://link.springer.com/book/10.1007/978-3-031-90494-3) (2025) | Rosenbaum | [iTOS：两项观测研究的数据与 R 分析代码](https://cran.r-project.org/package=iTOS) |  | [48 / 48](books/rosenbaum-observational-studies-theory/) |
| [*Propensity Score Analysis: Statistical Methods and Applications*](https://www.stata.com/bookstore/propensity-score-analysis/) (2e) | Guo, Fraser | [第 3–11 章 Stata 示例与数据，另附 R 代码和数据](https://ssw.unc.edu/psa/) |  | [142 / 142](books/guo-fraser-propensity-score/) |
| [*Causal Mediation Analysis*](https://causalmedanalysis.github.io/) (2026) | Wodtke, Zhou | [作者的 R、Stata 复现程序及配套数据](https://github.com/causalMedAnalysis/repFiles) |  | [44 / 44](books/wodtke-zhou-causal-mediation/) |
| [*Design of Observational Studies*](https://link.springer.com/book/10.1007/978-3-030-46405-9) (2e, 2020) | Rosenbaum | [作者的 DOS2 包：R 代码、数据与例题](https://cran.r-project.org/package=DOS2) |  | [59 / 59](books/rosenbaum-design-observational-studies/) |
| [*Causal Inference for Statistics, Social, and Biomedical Sciences: An Introduction*](https://doi.org/10.1017/CBO9781139025751) (2015) | Imbens, Rubin | [Matsuura 对第 10.7 节的 R/Stan 复现与 CSV 数据](https://github.com/MatsuuraKentaro/reproducing_references/tree/main/Imbens_and_Rubin_2015/chap10) |  | [42 / 47](books/imbens-rubin-causal-inference/) |
| [*Handbook on Impact Evaluation: Quantitative Methods and Practices*](https://doi.org/10.1596/978-0-8213-8028-4) (2010) | Khandker, Koolwal, Samad | [世界银行的 Stata 习题程序与孟加拉国小额信贷数据](https://microdata.worldbank.org/index.php/catalog/436) | 是 | [⏸ 代码已写好，待手动下载数据](books/khandker-impact-evaluation-handbook/) |
| [*Research Design in the Social Sciences: Declaration, Diagnosis, and Redesign*](https://book.declaredesign.org/) (2023) | Blair, Coppock, Humphreys | [作者的 rdss 包：R 辅助函数与配套数据](https://declaredesign.org/r/rdss/) | 是 | [162 / 162](books/blair-coppock-humphreys-research-design/) |
| [*Causal Inference and Discovery in Python*](https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python) (2023) | Molak | [出版社章节笔记本使用的数据目录](https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python/tree/main/data) |  | [43 / 43](books/molak-causal-discovery-python/) |
| [*Targeted Learning in R*](https://tlverse.org/tlverse-handbook/) (在线草稿) | van der Laan, Coyle, Hejazi, Malenica, Phillips, Hubbard | [作者的 R 源码](https://github.com/tlverse/tlverse-handbook) · [案例数据](https://tlverse.org/tlverse-handbook/example-datasets.html) | 是 | [24 / 25](books/tlverse-targeted-learning/) |
| [*Impact Evaluation in Practice*](https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice) (2e, 2016) | Gertler, Martinez, Premand, Rawlings, Vermeersch | [世界银行 HISP 案例（Stata 与数据）](https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice) · [Beiser-McGrath 的 R 改写](https://lfbeisermcgrath.github.io/rimpactevaluation/) · [HISP 案例数据](https://raw.githubusercontent.com/lfbeisermcgrath/rimpactevaluation/master/data/evaluation.dta) | 是 | [60 / 60](books/gertler-impact-evaluation-practice/) |
| [*Causal Inference: The Mixtape*](https://mixtape-1ed.netlify.app/) (第 1 版，2021) | Cunningham | Python, R, Stata: [代码与数据](https://github.com/scunning1975/mixtape) | 是 | [312 / 312](books/causal-inference-mixtape/) |
| [*Causal Inference: The Remix*](https://mixtape.scunning.com/) （*The Mixtape* 第 2 版，Yale University Press, 2026） | Cunningham | R, Stata：写在[各章正文](https://mixtape.scunning.com/)中；[数据](https://github.com/scunning1975/mixtape)（RD 一章另用 [causal-inference-class](https://github.com/scunning1975/causal-inference-class)） | 是（在线版仍在修订） | [208 / 213](books/causal-inference-remix/) |
| [*The Effect: An Introduction to Research Design and Causality*](https://doi.org/10.1201/9781003226055) (第 1 版，2021) | Nick Huntington-Klein | Python, R, Stata: [数据](https://github.com/NickCH-K/causaldata) |  | [第 1 版：由第 2 版的复现覆盖](books/the-effect/) |
| [*The Effect: An Introduction to Research Design and Causality*](https://theeffectbook.net/) (第 2 版，2025) | Nick Huntington-Klein | Python, R, Stata: [章节代码](https://theeffectbook.net/ch-PartialIdentification.html)、[数据](https://github.com/NickCH-K/causaldata) | 是 | [144 / 144](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | Python: [代码](https://github.com/matheusfacure/python-causality-handbook) | 是 | [203 / 204](books/facure-brave-and-true/) |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | Python: [代码](https://github.com/matheusfacure/causal-inference-in-python-code) |  | [150 / 151](books/facure-causal-inference-in-python/) |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | Stata: [官方](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), Python, R, Stata: [社区版](https://github.com/vikjam/mostly-harmless-replication) |  | [1,381 / 1,384](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | Stata: [do 文件](https://www.masteringmetrics.com/resources/), [数据](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) |  | [425 / 427](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | Python, R, Stata, SAS: [代码与数据](https://miguelhernan.org/whatifbook) | 是 | [432 / 435](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | Python, R, Stata 代码：[2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | 是 | [309 / 365](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | Python, R: [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | 是 | [118 / 121](books/causalml-book/) |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | R: [代码](https://github.com/r-causal/causal-inference-in-R) | 是 | [147 / 147](books/barrett-causal-inference-in-r/) |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | R: [代码与数据](https://doi.org/10.7910/DVN/ZX3VEV) | 是 | [148 / 181](books/ding-first-course-causal-inference/) |
| [*Causal Analysis: Impact Evaluation and Causal Machine Learning with Applications in R*](https://mitpress.mit.edu/9780262545914/causal-analysis/) (2023) | Huber | R: [MIT Press 的 R 示例](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/14934/Causal_Analysis_R_examples.pdf)，数据在 [causalweight](https://cran.r-project.org/package=causalweight) |  | [43 / 48](books/huber-causal-analysis/) |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (2026 年 12 月出版) | de Chaisemartin, D'Haultfœuille | R, Stata：`ssc install cc_xd_didtextbook` |  | [84 / 93](books/de-chaisemartin-dhaultfoeuille-did/) |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | Python, R: [代码](https://github.com/jeremylhour/ml4econometrics) |  | [61 / 65](books/gaillac-lhour-ml-econometrics/) |

### 微观计量与面板数据

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Benchmarking with DEA, SFA, and R*](https://link.springer.com/book/10.1007/978-1-4419-7961-2) (2011) | Bogetoft, Otto | [作者的 R 包，含效率分析例题与 milkProd 等数据](https://cran.r-project.org/package=Benchmarking) |  | [12 / 12](books/bogetoft-otto-benchmarking/) |
| [*Applied Health Economics*](https://www.stata.com/bookstore/applied-health-economics/) (2e, 2012) | Jones, Rice, Bago d’Uva, Balia | [作者的分章 Stata 程序与数据，含 BHPS、HALS 调查子样本](https://www.york.ac.uk/economics/hedg/software/) |  | [203 / 211](books/jones-applied-health-economics/) |
| [*Bayesian Statistics and Marketing*](https://onlinelibrary.wiley.com/book/10.1002/0470863692) (1e, 2005) | Rossi, Allenby, McCulloch | [作者的 bayesm 包：R 模型代码与消费者数据集](https://cran.r-project.org/package=bayesm) |  | [27 / 34](books/rossi-allenby-bayesian-marketing/) |
| [*Regression Analysis of Count Data*](https://cameron.econ.ucdavis.edu/racd/count.html) (2e, 2013) | Cameron, Trivedi | [作者的分章数据与 Stata 程序，另含部分 R 示例](https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html) |  | [307 / 311](books/cameron-trivedi-count-data/) |
| [*Econometric Analysis of Panel Data*](https://link.springer.com/book/10.1007/978-3-030-53953-5) (6e, 2021) | Baltagi | [Springer 配套数据（ZIP）](https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5) · [Negash 的 Stata 复现](https://solomonegash.com/econometrics/baltagi/baltagi_panel_data_stata_code.html) |  | [96 / 97](books/baltagi-panel-data/) |
| [*Discrete Choice Methods with Simulation*](https://eml.berkeley.edu/books/choice2.html) (2e, 2009) | Train | [作者的混合 Logit 示例：MATLAB 程序、数据与输出](https://eml.berkeley.edu/Software/abstracts/train1006mxlmsl.html) | 是 | [41 / 41](books/train-discrete-choice/) |
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 共 2 卷) | Cameron, Trivedi | Stata: [do 文件与数据](https://www.stata-press.com/data/mus2.html) |  | [946 / 964](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | Stata: [数据](https://www.stata.com/texts/eacsap/), [UCLA 例题](https://stats.oarc.ucla.edu/stata/examples/eacspd/) |  | [122 / 122](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | Stata: [程序](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) |  | [508 / 512](books/cameron-trivedi-microeconometrics-mma/) |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | R: [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) |  | [138 / 138](books/croissant-millo-panel-data-r/) |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | Stata：SPost13 |  | [402 / 408](books/long-freese-categorical-dependent-variables/) |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | Stata: [数据](https://www.stata-press.com/data/mlmus4.html) |  | [252 / 268](books/rabe-hesketh-skrondal-multilevel/) |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | Stata: [数据](https://www.stata-press.com/data/ivrm2.html) |  | [228 / 232](books/mitchell-interpreting-regression-models/) |
| [*Model to Meaning: How to Interpret Statistical Models in R and Python*](https://marginaleffects.com/) (2026) | Arel-Bundock | Python, R: [marginaleffects](https://github.com/vincentarelbundock/marginaleffects)，代码在正文 | 是 | [131 / 132](books/arel-bundock-model-to-meaning/) |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | Python, R, Stata: [代码与数据](https://www.damianclarke.net/books/microeconometrics/) |  | [192 / 229](books/clarke-applied-microeconometrics/) |
| *Microeconometrics with R* (2025) | Croissant | R: [micsr](https://cran.r-project.org/package=micsr), [全书源文件](https://github.com/ycroissant/micsr_book) |  | [293 / 295](books/croissant-microeconometrics-with-r/) |

### 时间序列与预测

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | R: [fpp3](https://github.com/robjhyndman/fpp3) · Python | 是 | [118 / 119](books/hyndman-fpp-pythonic/) |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | R: [astsa](https://github.com/nickpoison/astsa) |  | [109 / 109](books/shumway-stoffer-time-series/) |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | Stata: [数据](https://www.stata-press.com/data/itsus1r.html) |  | [383 / 391](books/becketti-time-series-stata/) |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | R |  | [107 / 112](books/tsay-analysis-financial-time-series/) |
| [*Time Series: A Data Analysis Approach Using R*](https://www.routledge.com/Time-Series-A-Data-Analysis-Approach-Using-R/Shumway-Stoffer/p/book/9781041031642) (2e, 2026) | Shumway, Stoffer | [作者的 astsa 包：R 脚本与数据集](https://cran.r-project.org/package=astsa) |  | [144 / 145](books/shumway-stoffer-time-series-data-analysis/) |
| [*Multivariate Time Series Analysis with R and Financial Applications*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/multivariate-time-series-analysis-with-r-and-financial-applications) (2014) | Tsay | [MTS 包；作者书页另提供分章数据与部分 R 命令](https://cran.r-project.org/package=MTS) |  | [121 / 121](books/tsay-multivariate-time-series/) |
| [*Bayesian Inference in Dynamic Econometric Models*](https://academic.oup.com/book/6350) | Bauwens, Lubrano, Richard | [作者提供的部分 ARCH、货币需求与进口需求例题程序和数据](https://perso.uclouvain.be/luc.bauwens/Bayes/bayesian.htm) |  | [28 / 28](books/bauwens-bayesian-dynamic/) |
| [*Analysis of Integrated and Cointegrated Time Series with R*](https://link.springer.com/book/10.1007/978-0-387-75967-8) (2e, 2008) | Pfaff | [作者的 urca 包：单位根与协整检验的 R 示例和数据](https://cran.r-project.org/package=urca) |  | [118 / 118](books/pfaff-cointegrated-time-series/) |
| [*Nonlinear Time Series Analysis*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/nonlinear-time-series-analysis) | Tsay, Chen | [NTS 包；作者书页提供教材数据与部分 R 命令](https://cran.r-project.org/package=NTS) |  | [48 / 49](books/tsay-chen-nonlinear-time-series/) |
| [*Time Series Analysis with Applications in R*](https://homepage.stat.uiowa.edu/~kchan/TSA.htm) (2e, 2008) | Cryer, Chan | [TSA 数据与函数；作者书页另附逐章 R 脚本](https://cran.r-project.org/package=TSA) |  | [145 / 147](books/cryer-chan-time-series/) |
| [*Time Series Analysis*](https://econweb.ucsd.edu/~jhamilto/software.htm#book) (1994) | Hamilton | [Bell 与 Stigler 的部分 R 复现与数据（ZIP）](https://econweb.ucsd.edu/~jhamilto/RcompHam94_0.1.zip) |  | [112 / 112](books/hamilton-time-series/) |
| [*Applied Econometric Time Series*](https://time-series.net/home) (4e) | Enders | [RATS 程序与手册](https://www.time-series.net/manuals__code) · [分章数据](https://time-series.net/data_sets) |  | [285 / 289](books/enders-applied-time-series/) |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | Python, R, MATLAB: [代码与数据](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) |  | [183 / 183](books/paccagnini-macroeconometrics/) |

### 金融计量经济学

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | Python, R, Stata, EViews 指南 |  | [123 / 129](books/brooks-econometrics-for-finance/) |
| [*Financial Risk Modelling and Portfolio Optimisation with R*](https://bpfaff.r-universe.dev/FRAPO) (2e) | Pfaff | [作者的 FRAPO 包：R 示例与金融数据集](https://cran.r-project.org/package=FRAPO) |  | [66 / 72](books/pfaff-financial-risk-modelling/) |
| [*Introduction to Computational Finance and Financial Econometrics with R*](https://bookdown.org/compfinezbook/introFinRbook/) | Zivot | [在线草稿，含 R 示例与股票收益率案例数据](https://bookdown.org/compfinezbook/introFinRbook/Return-Calculations.html) | 是 | [96 / 96](books/zivot-computational-finance/) |
| [*Financial Risk Forecasting*](https://www.financialriskforecasting.com/) (2011) | Daníelsson | [官方 R、MATLAB、Python、Julia 代码与配套数据](https://www.financialriskforecasting.com/book-code/) |  | [55 / 55](books/danielsson-financial-risk-forecasting/) |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | Python, R: [代码](https://github.com/tidy-finance/website) | 是 | ⏸ 数据须 WRDS 订阅，暂不复现 |
| [*Empirical Asset Pricing: The Cross Section of Stock Returns*](https://www.wiley.com/en-us/empirical-asset-pricing-the-cross-section-of-stock-returns-p-9781118095041) (2016) | Bali, Engle, Murray | Python（Polars）：Ian Gow 的[配套读本](https://iangow.github.io/eap_py/)（非原书作者，在线草稿）、[代码](https://github.com/iangow/eap_py) | 是（仅配套读本） | ⏸ 数据须 WRDS 订阅，暂不复现 |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | R |  | [137 / 140](books/ruppert-matteson-sdafe/) |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | R |  | [127 / 133](books/tsay-financial-data-r/) |

### 经济学编程及相关教材

| 书名 | 作者 | 代码 | 免费在线 | StatsPAI 复现（一致 / 比较数） |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | Python: [代码](https://github.com/bashtage/python-introduction) | 是 | [61 / 62](books/sheppard-python-econometrics/) |
| [*Data Analysis Using Stata*](https://www.stata-press.com/data/daus4.html) (4e) | Kohler, Kreuter, Haensch | [出版社的 Stata 程序与数据（ZIP）](https://www.stata-press.com/data/daus4/daus4.zip) |  | [157 / 157](books/kohler-kreuter-data-analysis-stata/) |
| [*Handbook of Regression Modeling in People Analytics*](https://peopleanalytics-regression-book.org/) (2e) | McNulty | [章节含 R 与 Python 示例；配套数据包](https://cran.r-project.org/package=peopleanalyticsdata) | 是 | [86 / 103](books/mcnulty-people-analytics/) |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | Python | 是 | [102 / 102](books/turrell-coding-for-economists/) |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | Python, Julia | 是 | [40 / 40](books/quantecon-lectures/) |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | Python, R: [ISLP](https://github.com/intro-stat-learning/ISLP) | 是 | [97 / 98](books/islp-statistical-learning/) |
| [*Business Data Science: Combining Machine Learning and Economics to Optimize, Automate, and Accelerate Business Decisions*](https://www.mheducation.com/highered/product/business-data-science-combining-machine-learning-economics-optimize-automate-accelerate-business-decisions-taddy/M9781260452778.html) (2019) | Taddy | R: [代码与数据](https://github.com/TaddyLab/BDS) |  | [138 / 141](books/taddy-business-data-science/) |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | R, Stan | 是 | [80 / 85](books/gelman-hill-vehtari-ros/) |
| [*Applied Spatial Data Analysis with R*](https://link.springer.com/book/10.1007/978-1-4614-7618-4) (2e, 2013) | Bivand, Pebesma, Gómez-Rubio | [作者按章提供的第 2 版数据包和 R 脚本](https://asdar-book.org/) |  | [63 / 69](books/bivand-applied-spatial-data-r/) |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | Python: [代码](https://github.com/gdsbook/book) | 是 | [40 / 42](books/rey-geographic-data-science/) |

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
| 《因果推断导论》（中译本） | Imbens, Rubin | 格致出版社, 2025 | 中译本配套代码待核实；英文原版第 10.7 节复现见上方书单 |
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
├── cover.jpg          封面
├── <name>_data.py     下载并读取该书数据的模块（部分教材）
├── chNN_<topic>.py    每章一个 StatsPAI 脚本（jupytext percent 格式）
├── notebooks/         同一批脚本的运行结果
├── stata/chNN.do      Stata 参照运行
├── r/、data/          R 脚本和数据文件（部分教材）
├── original/          原书自带的代码（由 fetch_original.py 下载，版权归原作者）
└── parity/            Stata 导出的数字和 PARITY.md
tools/
├── compare.py         StatsPAI 与 Stata 逐例比较
├── build_notebooks.py 脚本 → 已运行的 notebook
├── fetch_original.py  把原书代码下载到各书的 original/
├── import_statspai_book.py  从 statspai-book 仓库生成我们自己那本书的代码
├── cover_wall.py      生成 README 中的两张封面墙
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
- **Tools and evidence.** [stata-code](https://github.com/brycewang-stanford/stata-code) (lets coding agents, Jupyter and VS Code drive Stata) · [statspai-book](https://github.com/brycewang-stanford/statspai-book) (Causal Inference with AI Agents, a free online book in English and Chinese) · [awesome-econometric-books-with-code](https://github.com/brycewang-stanford/awesome-econometric-books-with-code) (econometrics textbooks redone in Python and checked against Stata, number by number) · [p-hacking-lab](https://github.com/brycewang-stanford/p-hacking-lab) (measures specification search by coding agents)
- **Skills and workflows.** [Auto-Empirical-Research-Skills](https://github.com/brycewang-stanford/Auto-Empirical-Research-Skills) (agent skills for empirical research) · [Awesome-Journal-Skills](https://github.com/brycewang-stanford/Awesome-Journal-Skills) (journal-specific skill packs) · [Free-Research-Crew](https://github.com/brycewang-stanford/Free-Research-Crew) (a crew of RA agents, you stay the PI) · [Paper-WorkFlow](https://github.com/brycewang-stanford/Paper-WorkFlow) (staged workflow from idea to draft)

<!-- END statspai-ecosystem -->
