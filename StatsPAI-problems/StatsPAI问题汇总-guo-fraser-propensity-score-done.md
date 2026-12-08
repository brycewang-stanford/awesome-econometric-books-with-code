# StatsPAI 问题汇总 — Guo & Fraser《Propensity Score Analysis》（第 2 版，2015）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：下面各条都没有修。
  `src/statspai/matching/psmatch2.py` 与 1.47.0 相同；`KMResult.quantiles` 仍用 `S(t) <= 1 - p`
  且不带容差；`sp.match(method="nnmatch")` 仍只有 ATT / ATE 和总体标准误。
- 范围：作者的 Stata 语法（每节一个 Word 文档，第 3–11 章）。脚本在
  [`books/guo-fraser-propensity-score/`](../books/guo-fraser-propensity-score/)，逐例报告见
  [`parity/PARITY.md`](../books/guo-fraser-propensity-score/parity/PARITY.md)（118 ✅ · 0 ⚠️ · 8 ❌，126 项）。
- 复现数据：`read(...)` 来自 `books/guo-fraser-propensity-score/psa_data.py`（从 UNC 的书籍网站
  <https://ssw.unc.edu/psa/> 下载各章 Stata 数据到 `~/.cache/psa-data`）。下面的代码都在书的文件夹里运行。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.psmatch2(method="llr", llr_stata_compat=True)` 在某个控制组观测的核窗口里没有别的控制组观测时返回 NaN（无警告）；psmatch2 只去掉匹配到它的处理组观测。书中带宽 .06（默认）、.05、.01 全是 NaN，Stata ATT 3.1467、3.2062、2.7786 | 算错的数值（静默 NaN） | 9 |
| A2 | `KMResult.quantiles` 在 Kaplan–Meier 估计恰好等于 `1 - p` 时错过该时点：累乘得到 0.8500000000000003，`<= 0.85` 不成立，报下一个时点 7.6456（Stata `stci` 7.4487） | 算错的数值（浮点容差） | 5 |
| B1 | `sp.mixed(method="ml")` 在随机效应方差落在边界 0 时停在 9e-10 / 1e-8，不像 Stata 那样报告 0；ICC 因此是 8.9e-10 和 1.1e-8 | 边界处理不同 | 5 |
| B2 | `sp.cox(robust=...)` 或加权的稳健标准误默认没有 Stata 的 N/(N−1) 因子（差 1.8e-4，N = 2,723），要写 `ssc="stata"` | 约定差异 | 6, 7 |
| B3 | `sp.match(method="nnmatch", bias_adjust=True)` 在偏差校正回归的协变量完全共线时静默取 `lstsq` 的最小范数解（Stata 删去一个变量）：8.4.2 节三个高剂量设计的合并效应差 2.0%、0.5%、0.02%（其余 39 个一致到 1e-14） | 共线处理不同（疑似） | 8 |
| C1 | `sp.match(method="nnmatch")` 没有 ATC，也没有样本平均效应（SATE/SATT/SATC）的标准误（`nnmatch` 默认报的就是样本标准误） | 缺功能 | 8 |
| C2 | `sp.psmatch2` 没有 `descending`（按倾向值降序匹配）和 `trim()`（psmatch2 `llr trim(#)`） | 缺功能 | 5, 9 |
| C3 | 没有 Gehan–Breslow–Wilcoxon 检验（`sts test d, wilcoxon`）；`sp.logrank_test(rho=1)` 是 Peto–Peto | 缺功能 | 5 |
| C4 | `sp.full_match` 没有 `min.controls` / `max.controls`；`sp.optimal_match` 不能用用户给的距离矩阵（书里用 rank(ps) 的距离） | 缺功能 | 5 |
| C5 | 没有 Hodges–Lehmann 对齐秩检验（`hodgesl`）和 Haviland 等的 `imbalance`（匹配集内加权的标准化差） | 缺功能 | 5 |
| C6 | `sp.mixed` 只支持嵌套随机效应，不能拟合交叉分类随机效应（`\|\| _all: R.schbl \|\| _all: R.mset`） | 缺功能 | 5 |
| C7 | `sp.mi_estimate` 不能直接汇总外部提供的多重插补数据（一组 DataFrame），要手工构造 `MICEResult` | 缺功能 / 不便 | 4, 8 |
| C8 | 没有 Hirano–Imbens 广义倾向值的 `gpscore` / `doseresponse`（变换处理变量、分块平衡检验、二次剂量反应函数）；`sp.dose_response(method="gps")` 是另一种设定 | 缺功能 | 10 |
| C9 | 没有 `corr2data`（按给定相关矩阵生成数据），第 11 章的 Monte Carlo 无法照做 | 缺功能 | 11 |
| C10 | `sp.path_analysis` 没有抽样权重和多组（multi-group）估计，第 6.5.3、7.3.3 节的 Mplus 模型无法照做 | 缺功能 | 6, 7 |
| D1 | `sp.tab` 不把 χ² 统计量作为结果返回，只能调内部的 `statspai.output.tab.association_tests` | 不便 | 4–7 |
| D2 | 常数项名称不统一：`sp.logit` / `sp.probit` 叫 `Intercept`，`sp.etregress` 和 `sp.mixed` 叫 `_cons` | 不便 | 4, 5 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 17 条逐条处理完毕：10 条已修，1 条此前已修，2 条不是问题，3 条未做，1 条不改（2026-12-08 决定）；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_matching_a.py`、`tests/test_book_dec08_matching_b.py`、`tests/test_book_dec08_survival.py`、`tests/test_book_dec08_multilevel_mcmc.py`、`tests/test_book_dec08_infer_misc.py` 和 `tests/test_book_dec08_nls_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。核窗口里没有别的控制组时，按 Stata 的做法用“处理组均值减去有定义的 `_y` 的均值”，不再返回 NaN。第 9 章带宽 .06：3.14665417402661（SE 1.70331524156793），与 Stata 一致；模拟数据上未定义的反事实个数也与 Stata `count` 相同。ledger 原来设想的“删掉处理组观测”规则会得到 3.5326，是错的 |
| A2 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`KMResult.quantiles` 的估计值、两条置信带和 `median_survival` 把与 1−p 相差 √eps 以内的台阶当作已到达，容差与 R `quantile.survfit` 相同。书中 aodserv=1 的 p15 从 7.645611 变为 7.448728（`stci, p(15)` 为 7.448729），p25 从 12.863002 变为 12.469237（Stata 12.46924） |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。两水平 `sp.mixed` 的方差在边界 0 时置为 0（同时满足三个条件才置零），重新求 σ²；新增 `MixedResult.on_boundary`，`summary()` 注明边界。方差全为零时 LR chi2 为 0、p 为 1，不给方差分量 SE，与 Stata 一致。书中 post2 的 ML ll −204.50994686329662，等于 Stata `e(ll_c)` |
| B2 | 不是问题 | 默认是 R `coxph` 的约定，docstring 已写明；`ssc="stata"` 复现 `stcox, vce(robust)` |
| B3 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。偏差校正回归在某个处理组内部共线时，按 Stata 的做法删去共线变量，不再取 `lstsq` 的最小范数解。书中 g4int1 的 ATET .287278132156174（SE .213140643856768），与 Stata 一致（原来 0.292422） |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.match(method="nnmatch")` 新增 ATC 和 `se_type="sample"` / `"population"`。cds 与 nn 两组数据上 ATE / ATT / ATC 乘两种 SE 共 12 个数字与 Stata `nnmatch` 全部一致，例如 cds ATC 的 sample SE 2.13353565329606 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.psmatch2` 新增 `descending=` 和 `trim=`。模拟数据上 trim(5) 剔除的行与 Stata 相同；kernel trim(5) 2.41284535123629（SE .301217730214213），llr trim(10) 2.49697791159357，与 Stata 一致 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.logrank_test` 新增 `test="logrank"` / `"wilcoxon"` / `"tware"` / `"peto"`。cancer 数据上四种检验分层与不分层的 chi2 与 Stata `sts test drug, <test> [strata(agecat)]` 差 1e-12 以内，例如 wilcoxon 23.4533245901265 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.full_match` 新增 `min_controls=` / `max_controls=` / `omit_fraction=` 和用户距离矩阵，`sp.optimal_match` 也接受距离矩阵。与 R optmatch 0.10.8 一致：总距离 3797 / 3808 / 3559 / 1712 等，匹配集结构和 pairmatch 313 完全相同。默认路径不变 |
| C5 | 未做 | Hodges–Lehmann 对齐秩检验主分支已有：`sp.rosenbaum_stratified(..., score="aligned_rank")` 的 deviate −2.167996，与 Guo 的 `hodgesl` 一致；本轮另加了 `align=`（mean / median / huber / hl）。Haviland 等的匹配集内加权 `imbalance` 是新功能，留待后续一轮 |
| C6 | 此前已修 | 主分支 `sp.mixed(..., crossed=True)` 可拟合交叉分类随机效应（上一轮加入，尚未发布），var(schbl) 0.0780，ll −198.434 |
| C7 | 已修（StatsPAI 495cad4e2，未发布） | `sp.mi_estimate` 接受一组 DataFrame，或一个长格式 DataFrame（Stata flong，列 `_mi_m` 或 `m_col=`，m=0 的行去掉）。与 Stata `mi estimate: regress` 一致：b .924870113013 等，SE .172494898608 等，df 24.3945690413 等 |
| C8 | 未做 | 新功能（Hirano–Imbens 的 gpscore / doseresponse 流程），留待后续一轮 |
| C9 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.corr2data`，按 Stata `corr2data` 的 n−1 除数，样本均值、标准差和相关系数精确到 1e-12 |
| C10 | 未做 | 新功能（`sp.path_analysis` 的抽样权重和多组估计），留待后续一轮 |
| D1 | 不是问题 | 1.47.0 已有：`sp.tab(..., output="dataframe").attrs["test"]` 含 chi2、pvalue、chi2_lr、cramers_v 等，`tab` 的 Returns 写明了 |
| D2 | 不改（2026-12-08 决定） | 留给负责人决定。`_cons` 来自 `multilevel/_core.py`、`_lmm_spec.py` 和 glmm 系列，整个 me* 家族都用 `_cons`（与 Stata `mixed` / `me*` 一致），Track A 脚本也按 `params["_cons"]` 取值；只改 `sp.mixed` 会让一个结果里出现两套写法，所以这一轮不做破坏性改名。负责人决定（2026-12-08）：保持 `_cons`，与 Stata `mixed` / `me*` 一致 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.psmatch2` 局部线性匹配在核窗口只有一个控制组观测时返回 NaN。** 书中 9.4.1 节（表 9.2）：
   ```python
   import numpy as np, statspai as sp
   from psa_data import read
   d = read("ch9/ch9data1")
   PS = ("married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam "
         "chdage2 chdage3 cgrage1 cgrage2 cgrage3 cra47a mental arrest psh17a sexual provide supervis "
         "other ra cidi cgneed").split()
   p = np.asarray(sp.logit("aodserv ~ " + " + ".join(PS), data=d).fitted_values())
   d["logit"] = np.log((1 - p) / p)
   d["extern"] = d.bc3_ept - d.pbc_ept
   for bw in (0.06, 0.05, 0.01, 0.8):
       r = sp.psmatch2(d, treat="aodserv", outcome="extern", pscore="logit",
                       method="llr", bwidth=bw, llr_stata_compat=True)
       print(bw, r.att)          # nan, nan, nan, 3.598116
   ```
   Stata：
   ```stata
   psmatch2 aodserv, outcome(extern) pscore(logit) llr           // r(att) = 3.14665445
   psmatch2 aodserv, outcome(extern) pscore(logit) llr bw(.05)   // 3.2061844
   psmatch2 aodserv, outcome(extern) pscore(logit) llr bw(.01)   // 2.77863044
   psmatch2 aodserv, outcome(extern) pscore(logit) llr bw(.8)    // 3.59811603
   ```
   带宽 .8 两边一致（差 4e-8），所以 `llr_stata_compat=True` 的算法本身是对的。原因：psmatch2 用
   `lpoly, deg(1)` 在每个控制组观测的倾向值处平滑控制组的结果；Epanechnikov 核的窗口里如果只有这个
   观测自己，局部线性回归无解，平滑值是缺失。psmatch2 把匹配到这些控制组观测的处理组观测去掉，其余照常
   计算 ATT。StatsPAI 让 NaN 一路传到 ATT（和每个 bootstrap 重复），没有任何警告。在这份数据里，带宽
   .06 时有 7 个控制组观测的窗口里没有别的控制组观测，.05 时 11 个，.01 时 65 个。9.4.2 节
   （`cds_pcss97`，`psmatch2 kuse, outcome(pcss97) pscore(logit) llr`，Stata ATT −5.1712）同样是 NaN。
   默认带宽就出问题，所以书中第 9 章的局部线性匹配几乎都无法复现。建议：跳过平滑值缺失的控制组（和匹配到
   它们的处理组），并在结果里报告去掉了多少观测。

2. **A2 Kaplan–Meier 分位数在恰好相等时差一个时点。** 书中 5.8.1 节，方案 5 的匹配样本：
   ```python
   s = read("ch5/svl_5")
   km = sp.kaplan_meier(s, "durm", "rrpt", group="aodserv")
   km.quantiles([0.15])          # aodserv = 1: 7.645611
   t = sp.kaplan_meier(s[s.aodserv == 1], "durm", "rrpt").survival_table
   t.survival[t.time.between(7.4, 7.5)]   # 0.8500000000000003
   ```
   Stata：
   ```stata
   use svl_5
   stset durm, failure(rrpt==1)
   stci if aodserv == 1, p(15)   // r(p15) = 7.448728
   ```
   处理组在 t = 7.4487 时 Kaplan–Meier 估计正好是 136/160 = 0.85，但 StatsPAI 逐项累乘得到
   0.8500000000000003，`S(t) <= 1 - p` 不成立，于是取下一个事件时间 7.6456。Stata 报 7.4487。
   其余 12 个样本的 26 个分位数完全一致。建议：比较时加一个相对容差（如 `S(t) <= 1 - p + 1e-12`），
   或者用整数计数算 `S(t)`。

## B. 约定或边界处理不同

1. **B1 随机效应方差在边界 0 时，`sp.mixed` 停在 1e-9 量级。** 书中 5.8.5 节：
   ```python
   s = read("ch5/post2")
   m = sp.mixed(s, "cccpros57", [], "mset", method="ml")
   sp.icc(m).estimate            # 8.87e-10
   s = read("ch5/post3")
   sp.icc(sp.mixed(s, "cccragg24", [], "mset", method="ml")).estimate   # 1.14e-08
   ```
   Stata：`xtreg cccpros57, i(mset) mle` 报 `e(rho)` = 0（书中注释也是 "ICC=0"），`cccragg24` 同样是 0。
   数值上都等于 0，影响不大；但 Stata 在边界上会说明（似然比检验用 chibar2），StatsPAI 只是停在一个
   很小的正数上，没有提示方差已到边界。另外 8 个不在边界上的 ICC 一致到 1e-7。

2. **B2 Cox 模型稳健标准误的小样本因子。** 书中 7.3.2 节：
   ```python
   s = read("ch7/survival")   # 加上 ate_w / att_w 权重，见 ch07_weighting.py
   sp.cox(s, "durm", "rrpt", COX, ties="breslow", robust="robust")          # 标准误比 Stata 小 1.8e-4（相对）
   sp.cox(s, "durm", "rrpt", COX, ties="breslow", robust="robust", ssc="stata")   # 与 Stata 一致
   ```
   Stata `stcox …, vce(robust)` 的三明治估计乘 N/(N−1)（N = 2,723，相对差 1/(2N) ≈ 1.8e-4）。
   默认不乘是 R `coxph` 的约定；`ssc="stata"` 已经提供，只是默认与 Stata 不同，文档里可以写明。

3. **B3 偏差校正回归的共线性。** 书中 8.4.2 节（表 8.7），四年级“学业能力变化”（`g4int`）高剂量组
   （`mcmin >= 380`）对控制组，50 份插补数据中的第 1 份：
   ```python
   import numpy as np, statspai as sp
   from psa_data import read
   base = "ageyc fmale blck whit hisp pcedu ipovl pcemft fthr tchange".split()
   x = "dicsagg2 dicsaca2 dccereg2 dccscom2 dccpros2 draggr2".split()
   f = read("ch8/g4int1"); m = f.mcmin.fillna(np.inf)
   f["treat"] = np.where((m > 0) & (m < 380), np.nan, (m >= 380).astype(float))
   r = sp.match(f, y="icsintch", treat="treat", covariates=base + x, method="nnmatch", estimand="ATT",
                n_matches=4, bias_adjust=True, vce="robust", vce_nn=4, metric="ivariance")
   r.params.iloc[0]     # 0.292422
   ```
   Stata：
   ```stata
   use g4int1
   gen treat = mcmin >= 380
   replace treat = . if mcmin > 0 & mcmin < 380
   teffects nnmatch (icsintch `base' `x') (treat), atet nneighbor(4) biasadj(`base' `x') ///
       vce(robust, nn(4)) metric(ivariance)     // ATET .287278
   ```
   50 份数据每一份都差 0.002–0.010，合并后差 2.0%（0.3126 对 0.3066）；`g4aca` 高剂量差 0.5%，
   `g5int` 高剂量差 0.02%。同一程序的其余 39 个设计（全部处理组、适当剂量组等）一致到 1e-14，所以匹配、
   距离和偏差校正的公式本身是对的。疑似原因：在 `g4` 的高剂量样本里 `dccereg2`、`dccscom2`、`dccpros2`
   完全共线（46 个处理组观测上秩为 16/17）。StatsPAI 的 `_wls_slopes`（`matching/nnmatch.py`）直接用
   `np.linalg.lstsq` 的最小范数解，不删变量也不警告；Stata 删去一个共线变量。回归样本上的拟合值相同，
   但用到回归样本之外的点（匹配的另一组）时预测值不同，偏差校正量随之不同。建议：与 `sp.regress` 一样
   检测共线并按 Stata 的顺序删去变量，至少给出警告。（未逐项核实是哪一组的回归退化，这是推断。）

## C. 缺功能

1. **C1 `nnmatch` 的 ATC 和样本标准误。** 书中 8.4.1 节：
   ```stata
   nnmatch pcss97 kuse male black age97 pcged97 mratio96 pcg_adc, m(4) tc(ate) bias(bias) robust(4)
   // SATE -4.703774, Std. Err. 1.76969（样本标准误，书中报告的）
   nnmatch ..., tc(ate) population bias(bias) robust(4)
   // PATE -4.703774, Std. Err. 1.765187
   nnmatch ..., tc(atc) ...
   ```
   `sp.match(method="nnmatch", estimand="ATE", bias_adjust=True, vce="robust", vce_nn=4)` 给出
   −4.703774 和 1.765187（总体标准误，与 `teffects nnmatch` 相同），没有样本标准误的选项；`estimand`
   只接受 `ATT` / `ATE`。ATC 只能用 `1 − d` 的 ATT 取负号来算（与 Stata 一致）。

2. **C2 `sp.psmatch2` 没有 `descending` 和 `trim()`。** 5.8.1 节和 5.8.5 节的贪婪匹配都是
   `psmatch2 d, pscore(p) caliper(c) noreplacement descending`（先随机排序）；9.4.1 节有
   `psmatch2 …, llr trim(2)`（以及 5、10）。StatsPAI 没有对应选项，所以这些匹配样本只能用书中保存的文件。

3. **C3 Gehan–Breslow–Wilcoxon 检验。** 5.8.1 节对 13 个样本都做 `sts test aodserv, wilcoxon`。
   `sp.logrank_test` 只有 `rho`（Fleming–Harrington G^ρ），`rho=1` 是 Peto–Peto 权重，不是 Gehan 的
   风险集大小权重。脚本改报对数秩检验（`sts test aodserv`），13 个全部一致。

4. **C4 最优匹配的选项。** 5.8.2 节在 R `optmatch` 里用 `rank(ps)` 的绝对差做距离：
   `fullmatch(d1, min.controls=1, max.controls=4)`（以及 2–4、1.33–5.32、2–7）和 `pairmatch(d1)`。
   `sp.full_match` 没有每组控制数的上下限；`sp.optimal_match` 只接受协变量加度量，不能传入距离矩阵。
   脚本使用书中保存的匹配集（`chpt5_2` 的 `fm vm1 … vm4 pm`）。

5. **C5 `hodgesl` 和 `imbalance`。** 5.8.3 节的 Hodges–Lehmann 对齐秩检验（完全匹配之后）和
   5.8.2、5.8.6 节的 `imbalance`（匹配集内加权的协变量差，Haviland、Nagin 和 Rosenbaum 2007）都是作者
   自己的 Stata 程序，StatsPAI 没有对应函数（`sp.balance_diagnostics` 给的是普通的标准化差）。

6. **C6 交叉分类随机效应。** 5.8.5 节：
   ```stata
   xtmixed cccpros57 intschb agey ... pmin05s || _all: R.schbl || _all: R.mset, mle emonly
   ```
   `sp.mixed` 的 `group` 只能是嵌套的分组。

7. **C7 外部插补数据的汇总。** 4.4.3 节和 8.4.2 节的 50 份插补数据是现成的文件。`sp.mi_estimate`
   只接受 `sp.mice` 的结果，脚本里只好手工构造
   `MICEResult(imputed_datasets=[...], n_imputations=50, ...)`（见 `gffit.mi_pool`）。建议让
   `sp.mi_estimate` 直接接受 DataFrame 列表（Stata `mi import flong`）。

8. **C8 Hirano–Imbens 广义倾向值。** 10.5 节和 10.6.2 节用 Bia 和 Mattei 的 `gpscore`
   （`t_transf(lnskew0)`、按块的平衡检验）和 `doseresponse`（处理变量与 GPS 的二次项、bootstrap 标准误）。
   `sp.dose_response(method="gps")` 的设定不同，也没有这些选项。

9. **C9 `corr2data`。** 11.2 节的 Monte Carlo 先用 `corr2data` 按给定相关矩阵生成数据，再做
   `psmatch2 …, descending`。StatsPAI 没有 `corr2data`（也缺 C2 的 `descending`）。

10. **C10 `sp.path_analysis` 的权重和多组。** 6.5.3 节在五个子类上做 Mplus 多组结构方程模型，7.3.3 节
    用 `WEIGHT IS ate_w`、`ESTIMATOR=MLR` 做加权结构方程模型。`sp.path_analysis` 不接受权重，也没有分组
    估计（等同 Stata `sem …, group()` 和 `[pw=]`）。

## D. 不便

1. **D1 `sp.tab` 的 χ²。** `sp.tab` 的结果里拿不到 Pearson χ² 统计量。
   本书有一百多个 `tab x d, chi2`，脚本只好用
   `association_tests(sp.tab(..., output="dataframe", margins=False, labels=False))["chi2"]`。
2. **D2 常数项名称。** 同一本书里 `sp.logit` / `sp.probit` 的常数项叫 `Intercept`，`sp.etregress`
   和 `sp.mixed` 叫 `_cons`（第 4 章用 probit 的 γ 计算风险函数时要按名字取常数项）。

## 不是 StatsPAI 的问题

- **Stata `etregress` 的 `hazard()`**（4.4.1 节）用的是第一步 probit 的系数，而不是最大似然估计的处理方程
  系数；脚本按 Stata 的做法用 `sp.probit` 的系数，结果一致。书中的 `treatreg` 已改名为 `etregress`。
- **`rbounds` 的 p 值精度**（第 11 章）：`rbounds` 用 1 − Φ(z) 计算上尾概率，小于 1e-12 时只剩舍入误差
  （如 6.7e-16 对 6.9e-16、0）。这些 p 值不比较，其余的 Γ 敏感性界一致。
- **书中旧语法**：`treatreg`、`mim`、`xtmixed`、`bs "…" "r(att)"` 在 Stata 18 中改写为 `etregress`、
  `mi estimate`、`mixed` 和对共享 bootstrap 样本的循环；不影响数值。
- **随机排序没有种子**：5.8.1 节的贪婪匹配先 `generate x=uniform()` 再排序，没有 `set seed`，书中的匹配
  样本本身就无法重现（与 StatsPAI 无关）。
- **仓库工具 `tools/compare.py`**：名为 `alpha`、`rho`、`lnsigma` 等的项被当作辅助参数静默跳过（第 6 章
  `alpha` 改名为 `cutoff`，第 4 章 `lnsigma` 改名为 `lnsig`）；单项结果是 NaN 时 `max()` 返回 NaN，
  会被报成 ❌（这里正好用来暴露 A1）。
