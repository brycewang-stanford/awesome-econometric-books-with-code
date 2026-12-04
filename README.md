<p align="center"><a href="README_EN.md">English</a> · <b>简体中文</b></p>

# Awesome 计量经济学教材 —— 附 StatsPAI 的 Python 版

[![parity](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml/badge.svg)](https://github.com/brycewang-stanford/awesome-econometric-books-with-code/actions/workflows/parity.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](requirements.txt)
[![StatsPAI](https://img.shields.io/badge/built%20with-StatsPAI-0a7d5a)](https://github.com/brycewang-stanford/StatsPAI)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

> ## 🔥 力荐 · [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) — Stata 与 R 的 Python 平替，为 AI Agent 而生
>
> - 🔁 **Stata / R 平替**：`reghdfe`、`csdid`、`rdrobust`、`synth`、`fixest`、`did` 等常用命令在 Python 中一站式替代，一个 `import statspai as sp` 搞定 DID / RD / IV / SCM / DML / matching
> - 🤖 **面向 Agent 设计**：结构化结果对象 + 内置 MCP Server，Claude / Codex 等智能体可直接调用、诊断、审计与出表
> - ⚡ **运行速度更快**：无需启动 Stata / R 会话，免许可证，纯 Python 流水线端到端提速
> - 🏛️ **同一团队维护**：StatsPAI 与本仓库由同一团队（Stanford REAP）开发和持续维护；本仓库的教材复现直接用来检验 StatsPAI 与 Stata 的一致性
>
> **[github.com/brycewang-stanford/StatsPAI](https://github.com/brycewang-stanford/StatsPAI)** · `pip install statspai` · MIT 开源 · 欢迎 ⭐ Star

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

  <strong>Stanford REAP × StatsPAI</strong> · 实证研究 AI 工具的学术工业级产品<br/>
  <sub>由斯坦福实证研究方法论团队打造，把计量教材的例题逐一用 Python 复现并与 Stata 核对</sub>

</div>

这是一份计量经济学教材清单，收录配有 **Python、R 或 Stata** 代码的教材；
同时为每本书提供**用 [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
编写的 Python 版**，并与 Stata 逐个数字核对。

大多数计量教材用 Stata 或 R 讲授。本仓库要说明的是：用 Python 把同一本书
从头做到尾，得到的**系数、标准误、检验统计量和样本量 N** 与书中的 Stata
结果完全一致。

```python
import statspai as sp
import wooldridge as woo

mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()]

# Wooldridge 例 15.1。Stata: ivregress 2sls lwage (educ = fatheduc), small
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())
```

## 本仓库已完成的 StatsPAI 版

| 教材 | 章节 | 与 Stata 18 的一致性 | 入口 |
|---|---|---|---|
| Wooldridge, *Introductory Econometrics*（第 7 版） | 第 2–18 章，书中全部数据例题 | **369 个全部一致** | [books/wooldridge-introductory-econometrics](books/wooldridge-introductory-econometrics/) |
| Cunningham, *Causal Inference: The Mixtape*（2021） | 第 2–10 章，书中 `Do/` 文件夹的全部代码（模拟部分不做比对） | **312 个全部一致** | [books/causal-inference-mixtape](books/causal-inference-mixtape/) |
| Angrist, Pischke, *Mastering 'Metrics*（2014） | 第 1、3–6 章，作者公开的全部 Stata 代码与数据 | **427 个中 425 个完全一致**，另 2 个是 Stata 自身的精度问题 | [books/mastering-metrics](books/mastering-metrics/) |
| Angrist, Pischke, *Mostly Harmless Econometrics*（2009） | 第 2–8 章，数据公开的表和图（MIT 两个数据库与作者的 do 文件） | **1,379 个中 1,376 个完全一致**，另 3 个是没有唯一解的分位数回归 | [books/mostly-harmless-econometrics](books/mostly-harmless-econometrics/) |
| Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD Designs*（2020, 2024） | *Foundations* 第 2–5 节（两个数据集）与 *Extensions* 第 2–5 节，作者复现代码中的全部代码段、表和图 | **365 个中 288 个完全一致**，另有 44 个置换 p 值在蒙特卡洛误差内一致；其余 33 个都查明了原因，其中 5 个是 Stata 18 一方的问题 | [books/practical-introduction-rd](books/practical-introduction-rd/) |
| Hill, Griffiths, Lim, *Principles of Econometrics* 5e（2018） | 第 2–16 章，Adkins & Hill《Using Stata for POE5》的全部例子（含蒙特卡洛） | **1,039 个中 1,022 个完全一致**，另 16 个相差在 1e-2 以内；17 个差异中没有 StatsPAI 算错的数字（8 个是 Stata 的 `arima`/`arch` 提前停止） | [books/principles-of-econometrics](books/principles-of-econometrics/) |
| Cameron, Trivedi, *Microeconometrics Using Stata* 2e（2022） | 第 3–15、17–28 章，作者的 do 文件（模拟用两边共用的随机数） | **908 个中 864 个完全一致**，另 13 个相差在 1e-2 以内；30 个差异全部查明了原因，其中有 StatsPAI 的错误（`panel_fgls`、`ivprobit` 标准误、`truncreg`） | [books/microeconometrics-using-stata](books/microeconometrics-using-stata/) |
| Hernán, Robins, *Causal Inference: What If*（2020） | 第二部分（第 11–17 章），Murray 版 Stata 代码的全部程序（含 bootstrap） | **430 个中 427 个完全一致**，另 2 个相差在 1e-2 以内；3 个差异中没有 StatsPAI 算错的数字 | [books/causal-inference-what-if](books/causal-inference-what-if/) |
| Stock, Watson, *Introduction to Econometrics* 4e（2019） | 第 2–7、9–13、15 章，作者提供复现程序的全部章节（Stata；第 15 章由 RATS 翻译） | **287 个全部一致** | [books/stock-watson-introduction-to-econometrics](books/stock-watson-introduction-to-econometrics/) |
| Huntington-Klein, *The Effect* 2e（2025） | 第 4、13–21 章，全部含 Stata 代码的章节（模拟用两边共用的随机数） | **142 个中 141 个完全一致**，剩下 1 个是 Stata `iweight` 的 N | [books/the-effect](books/the-effect/) |
| Hansen, *Econometrics*（2022） | 第 3、4、8、10–12、14–18、20、23–26 章，即作者提供 Stata 程序的全部章节 | **757 个中 752 个完全一致**，另 4 个相差在 1e-2 以内；5 个差异中没有 StatsPAI 算错的数字 | [books/hansen-econometrics](books/hansen-econometrics/) |
| Wooldridge, *Econometric Analysis of Cross Section and Panel Data* | 第 4–7、9–11、15–20 章：UCLA OARC Stata 代码中的全部例子（按第 1 版编号） | **122 个中 121 个完全一致**，另 1 个是按构造为零的常数项 | [books/wooldridge-cross-section-panel](books/wooldridge-cross-section-panel/) |
| Doğan, Taşpınar, *Introduction to Econometrics with Python*（2026） | 第 11–28 章（网站编号，对应 Stock & Watson 第 1–18 章），书中全部计量代码（含蒙特卡洛与交叉验证） | **368 个中 356 个完全一致**，另 9 个是蒙特卡洛覆盖率（误差内一致）、3 个相差在 1e-3 以内；没有 StatsPAI 算错的数字 | [books/dogan-econometrics-with-python](books/dogan-econometrics-with-python/) |

每本书都按章提供一个 Python 脚本（以及已运行的 notebook）、对应的 Stata
do 文件和一份一致性报告。“完全一致”指系数、标准误、N 和检验统计量的相对
误差不超过 1e-4（大多在 1e-10 以内）；每个例外都写明了原因。Wooldridge
目前唯一未解决的是例 17.5（Heckman 两步法）：系数完全相同，但 StatsPAI
报告的 N 是 428（被选择的样本），Stata 报告的是 753（probit 用的样本）。
复现过程中发现的 StatsPAI 问题汇总在
[StatsPAI问题汇总-Wooldridge-Mixtape-done.md](StatsPAI-problems/StatsPAI问题汇总-Wooldridge-Mixtape-done.md)、
[StatsPAI问题汇总-mastering-metrics-done.md](StatsPAI-problems/StatsPAI问题汇总-mastering-metrics-done.md)、
[StatsPAI问题汇总-mostly-harmless-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-mostly-harmless-econometrics-done.md)、
[StatsPAI问题汇总-practical-introduction-rd-done.md](StatsPAI-problems/StatsPAI问题汇总-practical-introduction-rd-done.md)、
[StatsPAI问题汇总-principles-of-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-principles-of-econometrics-done.md)、
[StatsPAI问题汇总-microeconometrics-using-stata-done.md](StatsPAI-problems/StatsPAI问题汇总-microeconometrics-using-stata-done.md)、
[StatsPAI问题汇总-causal-inference-what-if-done.md](StatsPAI-problems/StatsPAI问题汇总-causal-inference-what-if-done.md)、
[StatsPAI问题汇总-stock-watson-done.md](StatsPAI-problems/StatsPAI问题汇总-stock-watson-done.md)、
[StatsPAI问题汇总-the-effect-done.md](StatsPAI-problems/StatsPAI问题汇总-the-effect-done.md)、
[StatsPAI问题汇总-hansen-econometrics-done.md](StatsPAI-problems/StatsPAI问题汇总-hansen-econometrics-done.md)、
[StatsPAI问题汇总-wooldridge-cross-section-panel-done.md](StatsPAI-problems/StatsPAI问题汇总-wooldridge-cross-section-panel-done.md) 和
[StatsPAI问题汇总-dogan-econometrics-with-python.md](StatsPAI-problems/StatsPAI问题汇总-dogan-econometrics-with-python.md)。

## 优先清单：已翻译为 StatsPAI 的教材

清单上的十本书已全部完成。每本书都有作者或出版社发布的代码和数据；StatsPAI
版逐例与 Stata 核对。

| # | 教材 | 官方代码 | 数据 | 主要方法 |
|:-:|---|---|---|---|
| 1 | Angrist, Pischke, *Mastering 'Metrics* (2014) ✅ [已完成](books/mastering-metrics/) | 📊 [每张表一个 do 文件包](https://www.masteringmetrics.com/resources/) | [全部数据](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | 随机试验、回归、IV、RD、DiD |
| 2 | Angrist, Pischke, *Mostly Harmless Econometrics* (2009) ✅ [已完成](books/mostly-harmless-econometrics/) | 📊 [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive) · 🐍📘📊 [社区版](https://github.com/vikjam/mostly-harmless-replication) | 随代码提供（.dta） | 匹配、2SLS、稳健与聚类标准误、RD、DiD |
| 3 | Cattaneo, Idrobo, Titiunik, *A Practical Introduction to RD* (2020, 2024) ✅ [已完成](books/practical-introduction-rd/) | 🐍📘📊 [Foundations](https://github.com/rdpackages-replication/CIT_2020_CUP) · [Extensions](https://github.com/rdpackages-replication/CIT_2024_CUP) | 随代码提供（.dta / .csv） | rdrobust、rddensity、rdplot、局部随机化 |
| 4 | Hill, Griffiths, Lim, *Principles of Econometrics* 5e（Adkins, Hill, *Using Stata for POE5*） ✅ [已完成](books/principles-of-econometrics/) | 📊 [全部 do 文件](https://www.stata.com/texts/s4poe5/s4poe5_dofiles.zip) | [全部 Stata 数据](https://www.stata.com/texts/s4poe5/s4poe5_statadata.zip) | OLS、ARCH/GARCH、VAR/VEC、单位根、面板、受限因变量 |
| 5 | Cameron, Trivedi, *Microeconometrics Using Stata* 2e (2022) ✅ [已完成](books/microeconometrics-using-stata/) | 📊 [mus2.zip](https://www.stata-press.com/data/mus2/mus2.zip)（do 文件与数据） | 随代码提供 | 计数模型、分位数回归、非线性面板、GMM、bootstrap、lasso |
| 6 | Hernán, Robins, *Causal Inference: What If* (2020) ✅ [已完成](books/causal-inference-what-if/) | 📊 [Stata](https://miguelhernan.org/s/stata_part2.zip) · 📘 [R](https://miguelhernan.org/s/Rcode_WhatIf_part2.zip) · 🐍 [Python](https://github.com/jrfiedler/causal_inference_python_code) · 📘📊 [Murray 版](https://remlapmot.github.io/cibookex-r/) | [nhefs.dta](https://miguelhernan.org/s/nhefs.dta) | IPW、g-formula、倾向得分、IV、g-estimation、生存分析 |
| 7 | Stock, Watson, *Introduction to Econometrics* 4e (2019) ✅ [已完成](books/stock-watson-introduction-to-econometrics/) | 📊 [复现文件](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) · 📘 [*Econometrics with R*](https://www.econometrics-with-r.org/) | 同一页面 | HAC 标准误、面板、IV、时间序列 |
| 8 | Huntington-Klein, *The Effect* 2e (2025) ✅ [已完成](books/the-effect/) | 🐍📘📊 写在[各章正文](https://theeffectbook.net/)中 | [causaldata](https://github.com/NickCH-K/causaldata) | 匹配、DiD、事件研究、固定效应、合成控制 |
| 9 | Hansen, *Econometrics* (2022) ✅ [已完成](books/hansen-econometrics/) | 📘📊 + MATLAB [全部程序](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip) | [全部数据](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | GMM、bootstrap、非参数、门限模型 |
| 10 | Wooldridge, *Econometric Analysis of Cross Section and Panel Data* 2e (2010) ✅ [已完成](books/wooldridge-cross-section-panel/) | 📊 [UCLA OARC 例题](https://stats.oarc.ucla.edu/stata/examples/eacspd/)（部分章节） | [Stata 数据](https://www.stata.com/texts/eacsap/) | Wooldridge 初级教材的研究生续篇 |

## Python 版：StatsPAI

本仓库的全部复现都使用
**[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)**
（`pip install statspai`，需要 Python ≥ 3.10），一个开源的计量经济学与因果
推断 Python 工具包。每条 Stata 命令对应一次 Python 调用，不必再用
`statsmodels`、`linearmodels` 和手写公式拼凑：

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

每个章节脚本都在 StatsPAI 调用上方注明它对应的 Stata 命令；每本书的
README 列出章节目录和已知差异。脚本是
[jupytext](https://jupytext.readthedocs.io/) percent 格式的普通 Python
文件：可以直接运行，也可以在 VS Code 或 Jupyter 里当 notebook 打开，或者
直接看 `notebooks/` 里已运行的版本。

## 教材清单

🐍 Python · 📘 R · 📊 Stata · 🆓 可免费在线阅读 ·
**StatsPAI** = 本仓库中可运行的 StatsPAI 代码，附与 Stata 的一致性结果

- [入门与综合计量经济学](#入门与综合计量经济学)
- [因果推断与政策评估](#因果推断与政策评估)
- [微观计量与面板数据](#微观计量与面板数据)
- [时间序列与预测](#时间序列与预测)
- [金融计量经济学](#金融计量经济学)
- [经济学编程及相关教材](#经济学编程及相关教材)
- [待收录清单](#待收录清单)

## 入门与综合计量经济学

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics: A Modern Approach*](https://www.stata.com/bookstore/introductory-econometrics/) (8e, 2025) | Wooldridge | 数据：[Python](https://pypi.org/project/wooldridge/), [R](https://cran.r-project.org/package=wooldridge) | | [✅ 7e](books/wooldridge-introductory-econometrics/) |
| [*Using Python for Introductory Econometrics*](http://www.upfie.net/) (2e, 2024) | Heiss, Brunner | 🐍 [代码](https://github.com/danielbr2/U.FIE) | 🆓 | |
| [*Using R for Introductory Econometrics*](http://www.urfie.net/) (2e, 2020) | Heiss | 📘 | 🆓 | |
| [*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/) （Stock & Watson 配套） | Hanck, Arnold, Gerber, Schmelzer | 📘 [代码](https://github.com/mca91/EconometricsWithR) | 🆓 | |
| [*Introduction to Econometrics*](https://www.stata.com/bookstore/introduction-econometrics/) (4e, 2019) | Stock, Watson | 📊 [复现文件与数据](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html) | | [✅](books/stock-watson-introduction-to-econometrics/) |
| [*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/) （Stock & Watson 配套，2026） | Doğan, Taşpınar | 🐍 [数据](https://github.com/osmdogan/datasets) | 🆓 | [✅](books/dogan-econometrics-with-python/) |
| [*Principles of Econometrics*](http://www.principlesofeconometrics.com/poe5/poe5.html) (5e, 2018) | Hill, Griffiths, Lim | 📘📊 配套资料 | | [✅](books/principles-of-econometrics/) |
| [*Principles of Econometrics with R*](https://bookdown.org/ccolonescu/RPoE4/) （对应 POE 第 4 版） | Colonescu | 📘 [数据](https://github.com/ccolonescu/PoEdata) | 🆓 | |
| [*Using Stata for Principles of Econometrics*](https://www.stata.com/bookstore/using-stata-for-principles-of-econometrics/) (5e, 2018) | Adkins, Hill | 📊 [文件](https://www.stata.com/texts/s4poe5/) | | |
| [*Econometrics*](https://users.ssc.wisc.edu/~behansen/econometrics/) (2022) | Hansen | 📘📊 + MATLAB [程序](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip), [数据](https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip) | | [✅](books/hansen-econometrics/) |
| [*Probability and Statistics for Economists*](https://users.ssc.wisc.edu/~behansen/probability/) (2022) | Hansen | 📘 | | |
| [*Applied Econometrics with R*](https://www.zeileis.org/teaching/AER/) (2008) | Kleiber, Zeileis | 📘 [AER](https://cran.r-project.org/package=AER) | | |
| [*An Introduction to Modern Econometrics Using Stata*](https://www.stata.com/bookstore/modern-econometrics-stata/) (2e, 2026) | Baum | 📊 [数据](https://www.stata-press.com/data/imeus2.html) | | |
| [*Data Analysis for Business, Economics, and Policy*](https://gabors-data-analysis.com/) (2021) | Békés, Kézdi | 🐍📘📊 [代码](https://github.com/gabors-data-analysis/da_case_studies) | | |
| [*Doing Economics*](https://books.core-econ.org/doing-economics/index.html) (CORE Econ) | Tipoe, Becker | 🐍📘 + Excel | 🆓 | |
| [*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381) (2021) | Adams | 📘 [网站](https://sites.google.com/view/microeconometricswithr/) | | |
| [*Quantitative Social Science*](https://github.com/kosukeimai/qss) (2017; Stata 版 2021) | Imai | 📘📊 | | |
| [*计量经济学及 Stata 应用*](http://www.econometrics-stata.com/) (第 2 版, 2024) | 陈强 | 📊 [数据与程序](http://www.econometrics-stata.com/col.jsp?id=101) | | |

## 因果推断与政策评估

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Causal Inference: The Mixtape*](https://mixtape.scunning.com/) (2021; 第 2 版 *The Remix*, 2026) | Cunningham | 🐍📘📊 [代码](https://github.com/scunning1975/mixtape) | 🆓 | [✅](books/causal-inference-mixtape/) |
| [*The Effect*](https://theeffectbook.net/) (2e, 2025) | Huntington-Klein | 🐍📘📊 [数据](https://github.com/NickCH-K/causaldata) | 🆓 | [✅](books/the-effect/) |
| [*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/) | Facure | 🐍 [代码](https://github.com/matheusfacure/python-causality-handbook) | 🆓 | |
| [*Causal Inference in Python*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/) (2023) | Facure | 🐍 [代码](https://github.com/matheusfacure/causal-inference-in-python-code) | | |
| [*Mostly Harmless Econometrics*](https://www.mostlyharmlesseconometrics.com/) (2009) | Angrist, Pischke | 📊 [官方](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive), 🐍📘📊 [社区版](https://github.com/vikjam/mostly-harmless-replication) |  | [✅](books/mostly-harmless-econometrics/) |
| [*Mastering 'Metrics*](https://www.masteringmetrics.com/) (2014) | Angrist, Pischke | 📊 [do 文件](https://www.masteringmetrics.com/resources/), [数据](https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/Mastering-Metrics-All-Data-Files.zip) | | [✅](books/mastering-metrics/) |
| [*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (2020) | Hernán, Robins | 🐍📘📊 + SAS [代码与数据](https://miguelhernan.org/whatifbook) | 🆓 | [✅](books/causal-inference-what-if/) |
| *A Practical Introduction to Regression Discontinuity Designs*: [Foundations](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf) (2020), [Extensions](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf) (2024) | Cattaneo, Idrobo, Titiunik | 🐍📘📊 代码：[2020](https://github.com/rdpackages-replication/CIT_2020_CUP), [2024](https://github.com/rdpackages-replication/CIT_2024_CUP) | 🆓 | [✅](books/practical-introduction-rd/) |
| [*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/) (2024) | Chernozhukov, Hansen, Kallus, Spindler, Syrgkanis | 🐍📘 [notebooks](https://github.com/CausalAIBook/MetricsMLNotebooks) | 🆓 | |
| [*Causal Inference in R*](https://www.r-causal.org/) | Barrett, D'Agostino McGowan, Gerke | 📘 [代码](https://github.com/r-causal/causal-inference-in-R) | 🆓 | |
| [*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793) (2024) | Ding | 📘 [代码与数据](https://doi.org/10.7910/DVN/ZX3VEV) | 🆓 | |
| [*Causal Inference with Differences-in-Differences*](https://press.princeton.edu/isbn/9780691264172) (2026 年 12 月出版) | de Chaisemartin, D'Haultfœuille | 📘📊 `ssc install cc_xd_didtextbook` | | |
| *Machine Learning for Econometrics* (2025) | Gaillac, L'Hour | 🐍📘 [代码](https://github.com/jeremylhour/ml4econometrics) | | |

## 微观计量与面板数据

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Microeconometrics Using Stata*](https://www.stata.com/bookstore/microeconometrics-stata/) (2e, 2022, 共 2 卷) | Cameron, Trivedi | 📊 [do 文件与数据](https://www.stata-press.com/data/mus2.html) | | [✅](books/microeconometrics-using-stata/) |
| [*Econometric Analysis of Cross Section and Panel Data*](https://www.stata.com/bookstore/econometric-analysis-cross-section-panel-data/) (2e, 2010) | Wooldridge | 📊 [数据](https://www.stata.com/texts/eacsap/), [UCLA 例题](https://stats.oarc.ucla.edu/stata/examples/eacspd/) | | [✅](books/wooldridge-cross-section-panel/) |
| [*Microeconometrics: Methods and Applications*](https://cameron.econ.ucdavis.edu/mmabook/mma.html) (2005) | Cameron, Trivedi | 📊 [程序](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html) | | |
| [*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160) (2018) | Croissant, Millo | 📘 [plm](https://cran.r-project.org/package=plm), [pder](https://cran.r-project.org/package=pder) | | |
| [*Regression Models for Categorical Dependent Variables Using Stata*](https://www.stata.com/bookstore/regression-models-categorical-dependent-variables/) (3e, 2014) | Long, Freese | 📊 SPost13 | | |
| [*Multilevel and Longitudinal Modeling Using Stata*](https://www.stata.com/bookstore/multilevel-longitudinal-modeling-stata/) (4e, 2022) | Rabe-Hesketh, Skrondal | 📊 [数据](https://www.stata-press.com/data/mlmus4.html) | | |
| [*Interpreting and Visualizing Regression Models Using Stata*](https://www.stata.com/bookstore/interpreting-visualizing-regression-models/) (2e, 2021) | Mitchell | 📊 [数据](https://www.stata-press.com/data/ivrm2.html) | | |
| [*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/) (2026) | Clarke | 🐍📘📊 [代码与数据](https://www.damianclarke.net/books/microeconometrics/) | | |
| *Microeconometrics with R* (2025) | Croissant | 📘 [micsr](https://cran.r-project.org/package=micsr), [全书源文件](https://github.com/ycroissant/micsr_book) | | |

## 时间序列与预测

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/) (3e) · [*the Pythonic Way*](https://otexts.com/fpppy/) (2025) | Hyndman, Athanasopoulos (+ Garza, Challu, Mergenthaler, Olivares) | 📘 [fpp3](https://github.com/robjhyndman/fpp3) · 🐍 | 🆓 | |
| [*Time Series Analysis and Its Applications: With R Examples*](https://github.com/nickpoison/tsa5) (5e, 2025) | Shumway, Stoffer | 📘 [astsa](https://github.com/nickpoison/astsa) | | |
| [*Introduction to Time Series Using Stata*](https://www.stata.com/bookstore/introduction-to-time-series-using-stata/) (rev. 2020) | Becketti | 📊 [数据](https://www.stata-press.com/data/itsus1r.html) | | |
| [*Analysis of Financial Time Series*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition) (3e, 2010) | Tsay | 📘 | | |
| [*Macroeconometrics*](https://www.degruyterbrill.com/document/isbn/9783111572802/html) (2026) | Paccagnini | 🐍📘 + MATLAB [代码与数据](https://github.com/AlessiaPaccagnini/Macroeconometrics_book) | | |

## 金融计量经济学

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introductory Econometrics for Finance*](https://www.cambridge.org/features/economics/brooks/) (4e, 2019) | Brooks | 🐍📘📊 + EViews 指南 | | |
| [*Tidy Finance with R* / *with Python*](https://www.tidy-finance.org/) (2023 / 2024) | Scheuch, Voigt, Weiss, Frey | 🐍📘 [代码](https://github.com/tidy-finance/website) | 🆓 | |
| [*Statistics and Data Analysis for Financial Engineering*](https://people.orie.cornell.edu/davidr/SDAFE2/) (2e, 2015) | Ruppert, Matteson | 📘 | | |
| [*An Introduction to Analysis of Financial Data with R*](https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r) (2012) | Tsay | 📘 | | |

## 经济学编程及相关教材

| 书名 | 作者 | 代码 | | StatsPAI |
|---|---|---|:-:|:-:|
| [*Introduction to Python for Econometrics, Statistics and Data Analysis*](https://www.kevinsheppard.com/teaching/python/notes/) (5e, 2021) | Sheppard | 🐍 [代码](https://github.com/bashtage/python-introduction) | 🆓 | |
| [*Coding for Economists*](https://aeturrell.github.io/coding-for-economists/) | Turrell | 🐍 | 🆓 | |
| [*QuantEcon Lectures*](https://quantecon.org/lectures/) | Sargent, Stachurski | 🐍 + Julia | 🆓 | |
| [*An Introduction to Statistical Learning*](https://www.statlearning.com/) (ISLR2 2021 / ISLP 2023) | James, Witten, Hastie, Tibshirani, Taylor | 🐍📘 [ISLP](https://github.com/intro-stat-learning/ISLP) | 🆓 | |
| [*Regression and Other Stories*](https://avehtari.github.io/ROS-Examples/) (2020) | Gelman, Hill, Vehtari | 📘 + Stan | 🆓 | |
| [*Geographic Data Science with Python*](https://geographicdata.science/book/) | Rey, Arribas-Bel, Wolf | 🐍 [代码](https://github.com/gdsbook/book) | 🆓 | |

## 待收录清单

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

## 如何核对一致性

1. `stata/` 中的 do 文件在 Stata 18 中运行每个例题，并用两个小工具
   （[`tools/stata`](tools/stata)）导出每个系数、标准误、N 和检验统计量。
2. [`tools/compare.py`](tools/compare.py) 运行 Python 脚本，收集所有按例题
   命名的结果（`ex8_4`、`ex15_5_robust` 等），逐项与 Stata 导出结果比较。
3. ✅ 表示最大相对误差 ≤ 1e-4（`.dta` 数据浮点存储的精度上限），⚠️ 表示
   ≤ 1e-2，❌ 表示更大。每个 ⚠️ 或 ❌ 都写明原因；绝不为了凑出一致而调整
   代码。

Stata 结果已提交到仓库，因此 [CI 工作流](.github/workflows/parity.yml)
不需要 Stata，就能在每次推送和每周定时用最新版 StatsPAI 重跑所有教材。
如果某个 StatsPAI 新版本改变了任何一个数字，构建就会失败。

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

## 许可

代码采用 [MIT](LICENSE) 许可。各教材版权归其作者和出版社所有；本仓库不复制
任何教材正文，只包含在公开数据上重跑书中例题的代码。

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

<sub><strong>Stanford REAP × StatsPAI</strong> · 实证研究 AI 工具的学术工业级产品</sub>

</div>

<!-- BEGIN statspai-ecosystem (generated from brycewang-stanford/ecosystem.json) -->

## StatsPAI ecosystem

- **Library.** [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (causal inference and econometrics in Python, checked against R and Stata)
- **Tools and evidence.** [stata-code](https://github.com/brycewang-stanford/stata-code) (lets coding agents, Jupyter and VS Code drive Stata) · [statspai-book](https://github.com/brycewang-stanford/statspai-book) (online book, in progress) · [awesome-econometric-books-with-code](https://github.com/brycewang-stanford/awesome-econometric-books-with-code) (twelve textbooks redone in Python, checked against Stata) · [p-hacking-skills](https://github.com/brycewang-stanford/p-hacking-skills) (measures specification search by coding agents)
- **Skills and workflows.** [Auto-Empirical-Research-Skills](https://github.com/brycewang-stanford/Auto-Empirical-Research-Skills) (agent skills for empirical research) · [Awesome-Journal-Skills](https://github.com/brycewang-stanford/Awesome-Journal-Skills) (journal-specific skill packs) · [Free-Research-Crew](https://github.com/brycewang-stanford/Free-Research-Crew) (a crew of RA agents, you stay the PI) · [Paper-WorkFlow](https://github.com/brycewang-stanford/Paper-WorkFlow) (staged workflow from idea to draft)

<!-- END statspai-ecosystem -->
