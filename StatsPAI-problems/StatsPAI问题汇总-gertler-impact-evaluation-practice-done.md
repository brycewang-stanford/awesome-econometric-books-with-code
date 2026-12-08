# StatsPAI 问题汇总 — Gertler 等《Impact Evaluation in Practice》（第 2 版，2016）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新发行版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`，并把主分支（`99e7c11bf`）装进一个临时虚拟环境重跑有疑问的条目：
  B4（`sp.panel` 的 `time="round"`）和 C1（`sp.regress` 的频数权重）主分支已修好 / 已加上，待发布；其余各条主分支上仍在。
- 范围：书中贯穿第 2 部分的 HISP（医疗保险补贴项目）案例，第 3、4、5、6、7、8、15 章（前后对比、随机分配、
  工具变量和随机推广、断点回归、双重差分、匹配、样本量计算）。参照代码是世界银行官方的
  `3. IEP Technical Companion Do File.do`，以及 Beiser-McGrath 的 R 复现（多出平衡表、三次项和窗口 RDD、`MatchIt` 匹配后 DiD 等）。
  脚本在 [`books/gertler-impact-evaluation-practice/`](../books/gertler-impact-evaluation-practice/)，逐例报告见
  [`parity/PARITY.md`](../books/gertler-impact-evaluation-practice/parity/PARITY.md)（60 ✅ · 0 ⚠️ · 0 ❌ · 0 🎲，共 60 个结果）。
- 复现数据：`hisp()` 来自 `books/gertler-impact-evaluation-practice/iepfit.py`，读 `iep_data.py` 下载的
  `evaluation.dta`（缓存在 `~/.cache/iep-data`）；匹配用的随机顺序和自助法抽样由 `python iep_data.py` 用 NumPy
  生成，写成 CSV 给 Stata 读。
- 结论：**没有算错的数值**，60 个可比结果全部一致。问题集中在：`sp.psmatch2(replace=False)` 与 Stata
  `psmatch2, noreplacement` 的匹配规则不同（B1）、`pstest()` 遇到缺失协变量的行会崩（B2）、`sp.rddensity`
  附带的二项检验窗口与 Stata / R 不同（B3），以及样本量计算缺少求解器（C2）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.psmatch2(replace=False)` 不是 Stata `psmatch2 ..., noreplacement` 的匹配规则：同一数据、同一顺序、同一倾向得分，ATT −9.914035 对 −9.878382 | 与 Stata 不一致 | 8 |
| B2 | `PSMatch2Result.pstest()` 在匹配数据里有一行协变量缺失时崩溃（`LinAlgError: SVD did not converge`） | 报错 | 8 |
| B3 | `sp.rddensity` 附带的二项检验窗口与 Stata `rddensity` 3.0、R `rddensity` 2.6 不同（第一个窗口半宽 0.114 对 0.192）；密度检验本身完全一致 | 与 Stata 不一致 | 6 |
| B4 | `sp.panel(..., time="round")` 在 `round` 同时是回归元时报 "The column label 'round' is not unique"（主分支已修，待发布） | 报错（已修待发布） | 7 |
| B5 | `sp.ivreg` 的非稳健标准误除以 N−K（= `ivregress 2sls, small`），Stata `ivregress` 默认除以 N | 默认值不同 | 5 |
| C1 | 1.47.0 的 `sp.regress` 没有频数权重（Stata `[fweight=]`）（主分支已加 `weights_as="frequency"`，待发布） | 缺功能（已加待发布） | 8 |
| C2 | 样本量计算没有"求每组样本量 / 每群样本量"的求解器：`sp.power("cluster_rct", cluster_size=None)` 报 TypeError；`sp.power("rct", n=None)` 给总样本 2007，不是每组取整（Stata / `sampsi` 每组 1004） | 缺功能 | 15 |
| D1 | `sp.ivreg(vce="cr2")` 能用且与 R `estimatr::iv_robust` 一致，但文档没写，"Unknown robust option" 的报错列表里也没有 `cr2` | 文档 | 5 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 8 条逐条处理完毕：5 条已修，2 条此前已修，1 条不是问题；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_matching_a.py`、`tests/test_book_dec08_expt.py` 和 `tests/test_book_dec08_infer_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.psmatch2(replace=False)` 改按 Stata `noreplacement` 的规则匹配，书中数据 ATT −9.87838181（SE .206219407），与 Stata 一致（原来 −9.914035）；`descending` 与 caliper 的组合也对过。`replace=False` 配 bootstrap SE 现在报错 |
| B2 | 已修（StatsPAI 495cad4e2，未发布） | `pstest()` 遇缺失协变量不再崩溃：每个协变量的统计量用该变量有值的行，probit 用完整行，与 Stata 一致。书中数据 MeanBias 22.7916、B 4.757027 全部对上 |
| B3 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.rddensity` 附带的二项检验窗口改按 R rddensity 2.6 / Stata rddensity 3.0 的规则，在默认、h=5、(5, 8)、1、(1, 30) 下都与 R 一致。密度估计、带宽、检验统计量不变 |
| B4 | 此前已修 | 主分支 `sp.panel(time="round")` 在 `round` 同时作回归元时可以估计，xtenrolled −8.163337 |
| B5 | 不是问题 | 有意的默认值，等于 `ivregress 2sls, small`；`small=False` 给出 Stata 默认（0.348601）。本轮在 `sp.iv` 的模块文档里写明了 `small=` |
| C1 | 此前已修 | 主分支 `sp.regress(weights_as="frequency")` 可用，nobs 为权重之和 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.power` 求 n 时按每臂向上取整（Stata `power twomeans` 的规则），并给出 `n_exact`、`n_per_arm`；`cluster_rct` 新增求每群规模（`cluster_size=None`）和求群数，均与 Stata 一致 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ivreg` 用 `parse_se_request` 检查 `vce`，报错列出 nonrobust / robust / hc0–hc3 / cluster / cr2 / cr3 / jackknife / wild / conley，docstring 写明了 cr2、cr3、jackknife、wild、wre、boottest 和 conley |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

没有。60 个可比结果（OLS / 聚类 CR1 / CR2 / HC2、IV、固定效应、probit、`psmatch2` 有放回匹配及其解析标准误、
`pstest` 的偏差和方差比、`rddensity`、`rdrobust`、`power twomeans`、`loneway`）全部 ✅（差 ≤ 1e-4）。

## B. 与 Stata 不一致 / 报错 / 默认值不同

1. **B1 `sp.psmatch2(replace=False)` 的匹配规则不是 `psmatch2, noreplacement`（1.47.0 和主分支都在）。**
   第 8 章 Example 13，9,913 户（去掉一户缺基线协变量的），按 do-file 的做法先随机排序再做 1:1 最近邻匹配。
   ```python
   import statspai as sp
   from iepfit import CONTROLS, hisp, wide, match_order   # books/gertler-impact-evaluation-practice/iepfit.py
   wu = match_order(wide(hisp()))                         # 每户一行，按 NumPy 随机数 u 排序
   wu = wu[wu.age_hh.notna()].reset_index(drop=True)
   r = sp.psmatch2(wu, treat="enrolled", covariates=CONTROLS, outcome="health_expenditures1",
                   ps_model="probit", replace=False)
   r.att        # -9.914035
   ```
   Stata（同一排序，倾向得分用收紧收敛标准的 probit，与 StatsPAI 的收敛解相同）：
   ```stata
   import delimited using match_u.csv, clear asdouble     // python iep_data.py 写出
   merge 1:1 household_identifier using wide, nogen
   sort u
   probit enrolled $X, tolerance(1e-14) ltolerance(1e-14) nrtolerance(1e-14)
   predict double ps, pr
   psmatch2 enrolled, pscore(ps) out(health_expenditures1) noreplacement
   * r(att) = -9.878382；加 descending 为 -9.940139
   ```
   有放回匹配（默认）两边一致（ATT −9.95479，解析标准误 0.26356，✅）。不放回时三个数都不同，说明
   StatsPAI 走的是 `sp.match` 的贪心规则（处理组按 `m_order` 排序，默认按最小距离），而 `psmatch2` 是按数据
   当前顺序逐个处理组扫过去、用掉的对照不再用（`descending` 改为按倾向得分从大到小）。`sp.psmatch2` 的文档说
   它"忠实复现 Stata psmatch2"，但 `replace=False` 时并不是。建议 `replace=False` 默认按数据顺序处理（并支持
   `descending=`），与 `psmatch2` 一致；或者在文档里写明规则不同。本书只比较有放回的结果，不放回的
   `MatchIt` 表用 `sp.match(..., m_order="largest")` 对照 Mata 写的同一贪心规则（✅）。

2. **B2 `pstest()` 遇到缺失协变量的行会崩（1.47.0 和主分支都在）。** 同上的数据，但不去掉那一户
   （household 3045：有随访行、没有基线行，宽表里基线协变量全是缺失）：
   ```python
   wu = match_order(wide(hisp()))           # 9,914 户，含 1 户协变量缺失
   m = sp.psmatch2(wu, treat="enrolled", covariates=CONTROLS, outcome="health_expenditures1",
                   ps_model="probit")
   m.att        # -9.95479，与 Stata 一致（那一户本来就不参与匹配）
   m.pstest()   # LinAlgError: SVD did not converge
   ```
   错误出在 `_pstest._independent_columns`（对含 NaN 的协变量矩阵做 SVD）。Stata `pstest $X, both` 对同一
   数据正常输出（缺失的行不进入计算）。`psmatch2` 本身已经把这一行剔掉了，`pstest()` 却又用了整个数据框。
   建议 `pstest()` 只用匹配时实际使用的样本（或先按协变量做 listwise 删除）。本书在调用前先去掉这一户，
   匹配结果不变。

3. **B3 `sp.rddensity` 的二项检验窗口与 Stata / R 不同（1.47.0 和主分支都在）。** 第 6 章，治疗村全部
   户（两轮），贫困指数，断点 58：
   ```python
   dens = sp.rddensity(t, "poverty_index", c=58)           # t = hisp()[treatment_locality == 1]
   dens.estimate, dens.pvalue                               # -0.682211, 0.495106（与 Stata 一致）
   dens.model_info["binomial_tests"].head(1)                # half_width 0.114372, 16 / 14, p 0.8555
   ```
   Stata 18：`rddensity poverty_index, c(58)`（rddensity 3.0）打印的二项检验第一个窗口半宽 0.192，左 40、
   右 32，p = 0.4096；R `rddensity` 2.6 的 `summary()` 相同。密度检验本身（T、p、两侧带宽、两侧密度、标准误、
   有效样本数，9 个数）全部一致到 1e-6，只有二项检验部分不同。看起来 StatsPAI 用的是另一种初始窗口
   （由带宽或样本量推出的公式不同）。建议按 `rddensity` 的 `binoW` 默认规则（Stata / R 一致）计算窗口。
   本书不比较二项检验。

4. **B4 `sp.panel` 的时间变量同时是回归元时报错（主分支已修，待发布）。** 第 7 章 Example 10：
   ```python
   sp.panel(t, "health_expenditures ~ xtenrolled + round", entity="household_identifier", time="round",
            method="fe", cluster="locality_identifier")
   # ValueError: The column label 'round' is not unique
   ```
   Stata `xtset household_identifier round` + `xtreg health_expenditures xtenrolled round, fe vce(cluster locality_identifier)`
   没问题。本书把 `round` 复制一列 `period` 当时间索引，结果与 Stata 一致（−8.1633）。CHANGELOG `[Unreleased]`
   已记录修复。

5. **B5 IV 标准误的默认约定。** `sp.ivreg("health_expenditures ~ (enrolled ~ treatment_locality)", follow)` 的标准误
   除以 N−K（t 分布），等于 `ivregress 2sls ..., small`（也就是 do-file 里旧的 `ivreg`）；Stata `ivregress 2sls`
   默认除以 N。系数一致，标准误的相对差约 1e-4（N 约 9,900）。本书在 Stata 端加 `small`。建议在文档 / 迁移表里写明。

## C. 缺功能

1. **C1 频数权重（主分支已加，待发布）。** do-file 的匹配后回归 `reg health_expenditures1 enrolled [fweight=_weight]`；
   1.47.0 的 `sp.regress` 只有分析权重，`weights_as="frequency"` 被拒绝。本书把每行重复 `_weight` 次，结果与
   Stata 一致。主分支已支持 `weights_as="frequency"`。

2. **C2 样本量 / 群规模求解器（1.47.0 和主分支都在）。** 第 15 章的表都是"给定效应、功效，求样本量"：
   ```python
   sp.power("rct", n=None, effect_size=1, sigma=7.9941, power=0.8)
   # PowerResult(design='rct', power=0.8001, n=2007)   ← 总样本取整；Stata sampsi 每组 1004（共 2008）
   sp.power("cluster_rct", n=100, cluster_size=None, effect_size=1, icc=0.0406, sigma=7.9941, power=0.8)
   # TypeError: float() argument must be a string or a real number, not 'NoneType'
   ```
   Stata：`sampsi 7.84 6.84, p(0.8) sd1(7.994) sd2(7.994)` → 每组 1004；
   `power twomeans 7.84 6.84, sd(7.994) power(0.8) cluster k1(50) k2(50) rho(.0406)` → 每群 105 户（`nfractional`
   给小数解）。StatsPAI 的 `sp.power_ttest` 能求 t 检验的每组样本量（与 `power twomeans` 一致，✅），但正态近似
   （`sampsi`）只能求总样本、不按每组取整，群随机设计不能求群规模（也不能求群数）。本书用 SciPy 的 `brentq`
   对 `sp.power_rct` / `sp.power_cluster_rct` 求 80% 功效的小数解，再向上取整，与 Stata 一致。建议
   `sp.power("rct")` 报告每组样本量（`n_per_arm`，向上取整），`cluster_rct` 支持 `cluster_size=None` /
   `n_clusters=None` 求解。

## D. 文档和不便（不影响数值）

1. **D1 `sp.ivreg(vce="cr2")` 没写进文档。** R 复现用 `estimatr::iv_robust(..., clusters = locality_identifier)`
   （默认 CR2）。`sp.ivreg(..., cluster="locality_identifier", vce="cr2")` 能算，且与 `iv_robust` 一致
   （−9.49977 / 1.142234；加 11 个控制变量 −9.74090 / 0.951038），但 `sp.ivreg.__doc__` 里没有 `cr2`，传错值时的报错
   "Supported vce/robust values here: 'cluster', 'hc0', 'hc1', 'hc2', 'hc3', 'nonrobust', 'robust'" 也不列 `cr2`，
   用户会以为不支持。Stata 没有 IV 的 CR2，这两个数只和 R 对过，不计入 PARITY。

## 不是 StatsPAI 的问题

- **do-file 的 `psmatch2` ATT 是 −9.969，不是 −9.955。** do-file 让 `psmatch2 enrolled $X, out(...)` 自己拟合 probit，用的是
  Stata 默认的收敛标准；倾向得分与收敛解差约 1e-7，在几对几乎打平的匹配上翻转了 2 个对照，ATT 从 −9.955
  变成 −9.969。本书在 Stata 端先用收紧的 probit（`tolerance(1e-14)` 等）算 `ps`，再 `psmatch2 ..., pscore(ps)`，与
  StatsPAI 一致（✅）。
- **do-file 第 190 行有一行 `xxxx;`**，批处理运行到那里就停；本书的 `stata/ch08.do` 去掉了这一行。
- **do-file 把中心化的贫困指数存成 float**，本书用 double（第 6 章 Example 11）。
- **R 的 `MatchIt` 结果（−11.156 / −10.001）与本书（−11.095 / −9.990）不同**：R `glm` 的 probit 在离极大值约 1e-6 处就停，
  `MatchIt` 打平时的处理顺序也不同，匹配集合只有 5,923/5,928（完整模型）、5,731/5,928（限定模型）相同。这是
  R 端的收敛和打平问题；StatsPAI 和 Stata（Mata 写的同一贪心规则，收敛的 probit）一致。
- **`sampsi`、`iclassr`（STB sg65）、`sampclus`（STB sxd4）**：`iclassr`、`sampclus` 不在 SSC，本书用 Stata 自带的
  `loneway`（同一 ANOVA 估计的组内相关）和 `power twomeans, cluster` 代替。R 表里的"每组 40.5 个群"在 Stata
  里不能用（群数必须是整数），没有比较。
