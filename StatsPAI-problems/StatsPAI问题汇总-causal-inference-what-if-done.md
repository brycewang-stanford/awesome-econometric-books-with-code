# StatsPAI 问题汇总：Hernán & Robins《Causal Inference: What If》

- 复现范围：第二部分全部官方 Stata 代码（Program 11.1–17.5），见 `books/causal-inference-what-if/`
- StatsPAI 版本：发现于 1.46.6（Python 3.12）；2026-11-29 在 **1.47.0** 上逐条复测
- 对照基准：Stata 18
- 结果：427 ✅ · 2 ⚠️ · 1 ❌（3 处差异都不是 StatsPAI 算错）

## 1.47.0 复测结果

仍存在 8、已修 0、部分修复 0、撤销 1、未复测 0。各章脚本在 1.47.0 上重跑，仍是 427 ✅ · 2 ⚠️ · 1 ❌。
原文有三处说法不准确（B1、B6 部分撤销，B5 撤销），见各条下的说明。D 节是书中代码和数据的问题，不需复测。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C2 | `kaplan_meier` 分组标签变成字符串，按数值筛选静默得到空表 | 仍存在 | `group` 取值 `'0.0'`、`'1.0'`；`table[table.group == 0]` 0 行 |
| B1 | g-estimation 不支持删失权重和效应修饰（原文“没有对应函数”不准确） | 仍存在 | `sp.g_estimation` 无 `weights=`（`TypeError`）；不加权单参数 ψ = 3.461149，与手写闭式解一致；书中加权值 3.445899 |
| B2 | 没有结构嵌套 AFT 模型的 g-estimation | 仍存在 | 搜索只给出 `g_estimation`、`aft`（参数化 AFT） |
| B3 | 没有参数化生存 g-formula / IP 加权风险模型的标准化生存曲线 | 仍存在 | 没有人月展开加标准化生存曲线的函数；`ltmle_survival`、`causal_survival` 是别的估计量 |
| B4 | `g_computation` 的结果模型不能含交互项、不收公式 | 仍存在 | `KeyError: "['qsmk:smokeintensity'] not in index"`；`formula=` 为 `TypeError`。可改用 `sp.avg_comparisons`（3.518574） |
| B6 | `ipw` / `g_computation` 不支持公式和平方项（分类变量部分撤销） | 仍存在 | `I(age**2)`、`formula=` 报错；`C(education)` 可用 |
| C1 | 重抽样循环中重复告警 | 仍存在 | 500 次重抽样 969 条 `AssumptionWarning`（删行 500 + 多重设定 469） |
| C3 | 文档没写清 sandwich 标准误与加权回归做法的区别 | 仍存在 | `sp.ipw` 0.487073，加权回归 `cluster` 0.525829；文档只说等于 `teffects ipw` |
| B5 | `margins_at` / `margins` 只在估计样本上取平均，只能手写 | 撤销 | `sp.avg_predictions(m3, newdata=nhefs, variables={"qsmk": [0, 1]})` = 1.660267 / 5.178841，与书一致（1.46.6 已有） |

## 处理结果（StatsPAI main，2026-12-02）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C2 | 已修（⚠️ 行为变化） | `survival_table` / `quantiles()` 的 `group` 列是数据里的原值（`0.0`、`1.0`），`table[table.group == 0]` 可用。`median_survival[1]` 与 `["1.0"]` 都能取到。原来按字符串筛选的代码要改，见 MIGRATION.md |
| B1 | 已修 | `sp.g_estimation(weights="w_cens")` 在 NHEFS 上得 3.4458988（书中 3.445899）；`effect_modifiers=[["smokeintensity"]]` 得 2.859470 + 0.030041 × smokeintensity（书中两参数模型）。系数与 bootstrap 标准误在 `model_info["blip_coefficients"]` / `["blip_se"]`。按检验反推的网格置信区间没有做 |
| B4 | 已修 | `sp.g_computation(..., covariates=[..., "qsmk:smokeintensity"])`：处理 × 协变量交互项随反事实取值重算；线性模型下与 b_d + b_dx·mean(x) 一致到 1e-9 |
| B6 | 已修 | 所有收协变量列表的估计量都接受 `I(age**2)`、`age:wt`、`C(edu):age`（分类因子按公式的规则编码）。仍没有 `formula=` 参数 |
| C1 | 已修 | 行标签有重复的数据框（`df.sample(n, replace=True)`）视为同一设定的重抽样：不再累计设定数，删行提示每个函数和缺失列组合只出一次。重抽样后 `reset_index` 的数据框识别不出来，那种情况用 `sp.silence` |
| C3 | 已修（文档） | `sp.ipw` 的 docstring 和迁移表写明 sandwich 标准误与"先算权重再加权回归"的区别 |
| B2 | 已修 | 新增 `sp.snaft`。它精确求出阶梯函数估计方程的全部跳点，报告统计量最小的区间，并反转检验得到置信集。书中 Stata 结果全部复现，七个网格值一致到 1e-15，最小值 0.0021517045612841784。最小区间 [−0.051293, −0.042560] 包含 Stata 的 −0.0450169；置信区间 [−0.223144, 0.333144]，Stata 按网格得到 −0.22322 / 0.33318 |
| B3 | 已修 | 新增 `sp.gformula_survival`（按人时展开、合并 logistic 风险、标准化，delta 法 SE）。17.4 节 s0 / s1 为 .80513975233048 / .80702558771290，与 Stata（`predict double`）相同；17.3 节 IP 加权的值也相同；17.2 节 t = 24 的 SE 为 .0091914097694，Stata .00919140986015668。书中印出的值用 float 存预测值，与我们的双精度结果最多差 2.2e-7 |
| B5 | 无需处理 | 已撤销 |

## A. 数值错误

本书没有发现 StatsPAI 给出错误数值的情况。`sp.regress`（含 `weights=` + `cluster=`）、`sp.logit`
（同上，约 17.7 万行的人月数据）、`sp.glm`、`sp.iv`、`sp.ttest`、`sp.kaplan_meier`、`sp.ipw`
（点估计）、`sp.g_computation`（点估计）、`sp.lincom` 与 Stata 一致。

## B. 缺少的功能

1. **结构嵌套均值模型的 g-estimation**（第 14 章）〔B1｜1.47.0：仍存在〕：没有对应函数。网格搜索只能反复调用
   `sp.logit`，一参数和两参数的闭式解要自己写矩阵运算。

   1.47.0 实测：“没有对应函数”不准确。`sp.g_estimation`（1.46.6 就有）在
   `covariates_by_stage=[[]], propensity_covariates=[协变量列]` 下给出不加权的单参数闭式解
   3.461149。仍缺的是：`weights=`（书中用删失权重，ψ = 3.445899）、效应修饰的两参数 blip
   （ψ₁a + ψ₂a·smokeintensity）、按检验反推的网格置信区间。`sp.snmm` 的倾向得分和 blip 共用
   同一组协变量，无法分开设定（`stage_covariates=[[]]` 时倾向得分只有常数项，结果 2.5408 就是
   两组原始均值差）。
2. **结构嵌套加速失效时间模型（SNAFT）的 g-estimation**（Program 17.5）〔B2｜1.47.0：仍存在〕：没有对应函数
   （`sp.survreg` 是参数化 AFT，不是 g-estimation）。估计方程、人工删失、置信区间全部手写。
3. **生存结局的参数化 g-formula**（Program 17.4）和 IP 加权风险模型的标准化生存曲线（17.2–17.3）〔B3｜1.47.0：仍存在〕：
   没有封装函数，需要自己扩展人月数据、累乘 1 − hazard。
4. **`sp.g_computation` 的结果模型不能含处理×协变量交互项**〔B4｜1.47.0：仍存在〕（书中 Program 13.3 的
   `qsmk#c.smokeintensity`）。接口只接受 `covariates` 列名，处理变量单独传入；除了自己写
   `ml_Q` 估计器外无法指定交互。建议支持公式接口。

   1.47.0 实测：函数本身未变。不写 `ml_Q` 也有别的办法：先用公式拟合 `sp.regress`，再调
   `sp.avg_comparisons(m3, "qsmk", newdata=nhefs)`，得 3.518574（标准误 0.440367），与书中差值一致。
5. **`sp.margins_at` / `sp.margins` 只在估计样本上取平均**〔B5｜1.47.0：撤销〕，没有 Stata `margins, noesample`
   那样的选项。书中的标准化在全部 1,629 人（含 63 名结局删失者）上取平均，只能手写
   `model.predict(data.assign(qsmk=a))`。直接用 `margins_at` 会得到不同的标准化均值
   （E[Y(0)] 相对差约 6%），用户容易误用。

   1.47.0 实测：撤销“只能手写”。`sp.avg_predictions(m3, newdata=nhefs, variables={"qsmk": [0, 1]})`
   在全部 1,629 人上取平均，得 1.660267 / 5.178841（含标准误），1.46.6 上结果相同。`margins_at`
   本身的行为未变：传入 `nhefs` 仍只在 1,566 个估计样本上平均（1.756213 / 5.273587），也不提示；
   文档字符串写明了 “averaged over the estimation sample”。
6. **`sp.ipw` / `sp.g_computation` 不支持公式或分类变量**〔B6｜1.47.0：仍存在（公式、平方项）；分类变量部分撤销〕：书中的协变量含平方项和
   `ib(last).education` 等因子，需要手工构造全部哑变量和平方列。

   1.47.0 实测：“不支持分类变量”不对。`covariates=["sex", "C(education)"]` 两个函数都能用，结果与
   手工哑变量一致（`ipw` 2.618551，`g_computation` 2.604382），1.46.6 也如此。`I(age**2)`、
   `qsmk:smokeintensity` 和 `formula=` 仍报错，平方列仍需手工构造。

## C. 易用性

1. **重抽样循环中重复告警**〔C1｜1.47.0：仍存在〕：bootstrap 循环（每次一个新样本）里，`sp.regress` 每次都发
   `AssumptionWarning`（缺失值删行），并会发出“This is one of N distinct specifications …
   fitted in this session”的多重检验提示。500 次重抽样产生数百条告警；对重抽样数据，第二条提示
   并不适用（是同一个设定拟合在不同样本上）。

   复现：
   ```python
   import numpy as np, statspai as sp
   from whatif_data import read_data, boot_samples
   d = read_data()
   for s in boot_samples("ch15", d):
       sp.regress("wt82_71 ~ qsmk", data=s)
   ```

   1.47.0 实测：上面的代码在 `books/causal-inference-what-if/` 下可直接运行；500 次重抽样发出 969 条
   `AssumptionWarning`（删行 500 条、“One of N distinct specifications” 469 条），与 1.46.6 相同。
2. **`sp.kaplan_meier(..., group="qsmk")` 的 `survival_table["group"]` 是字符串**
   （`"0.0"`、`"1.0"`），原列是数值；`table[table.group == 0]` 静默返回空表。〔C2｜1.47.0：仍存在〕
3. `sp.ipw(se_method="sandwich")` 的标准误（0.4871）小于 Stata 对固定权重做 `cluster(seqn)`
   的结果（0.5258）。前者计入了倾向得分的估计误差，理论上更恰当，不是错误；建议在文档里写明与
   “先算权重再加权回归”做法的区别。〔C3｜1.47.0：仍存在〕

   1.47.0 实测：数值未变（0.487073 对 0.525829，点估计 3.440535 相同）。文档字符串写明
   `'sandwich'` 等于 Stata `teffects ipw` 的稳健标准误，但仍没有提到与加权回归做法的区别。

## D. 书中代码与数据本身的问题

1. **Program 17.5 的估计方程是阶梯函数**：人工删失指示变量随 ψ 跳变，目标函数在
   ψ ∈ [−0.0512, −0.0426] 上恒等于最小值 0.0021517。Mata `optimize()` 停在区间内的 −0.0450；
   不同的优化器会给出区间内不同的点。置信区间端点（−0.2232、0.3332）是确定的。
2. **Program 17.4 的 bootstrap 程序与点估计用的模型不同**：bootstrap 里多了
   `c.smkintensity82_71`。两边都按原代码分别复现。
3. **Program 16.5 的命令写成 `c.wt7`**（`wt71` 的缩写），依赖 Stata 的变量名缩写功能。
4. **抽样**：Stata 与 NumPy 的随机数发生器不同，bootstrap 的重抽样由 `whatif_data.py` 用固定
   种子一次性生成，两边读同一份 CSV。因此 bootstrap 结果与书中印刷值不同，但两个程序之间逐次一致。
