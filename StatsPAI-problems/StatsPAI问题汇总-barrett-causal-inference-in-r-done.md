# StatsPAI 问题汇总：Barrett、D'Agostino McGowan、Gerke《Causal Inference in R》

本文件汇总用 StatsPAI 复现《Causal Inference in R》（在线版，r-causal.org）时发现的问题，按严重程度排序。所有数值都与 Stata 18 MP 逐个比对；书里用的是 `propensity`、`halfmoon`、`MatchIt`、`WeightIt`、`lmw`、`marginaleffects`、`survey`、`rsample`、`tipr`、`mice`，凡 R 与 Stata 不一致的地方也一并记下。其他教材的问题见同目录下的其他文件。

- **StatsPAI 版本**：1.47.0（PyPI，仓库 `.venv`）。已对照 StatsPAI `main`（2026-12-03，`da3360381`）的 CHANGELOG `[Unreleased]`，下文各条未见修复。
- **Stata 版本**：18 MP。MatchIt 的贪心匹配、Crump 最优截断、`rsample::int_t` 在 Stata 中没有现成命令，用本书 `stata/` 下的 `nnround.ado`、`crump.ado`、`intt.ado` 实现（均与 R 结果逐位一致）。
- **比对结果**：146 项中 139 项一致，2 项 ⚠️，5 项 ❌。7 项中 6 项出自 `sp.match`（B1、C1），1 项是精确拟合的舍入噪声（D 节）。A1 是一个错误数值，parity 表里看不到，因为脚本绕开了它。
- **数据**：touringplans、causalworkshop、quartets、datasauRus 各包 GitHub 仓库固定 commit 的 `.rda`。
- **复现时间**：2026-12-03

## 处理结果（StatsPAI main，2026-12-05）

本报告的 7 条逐条处理完毕：6 条已修，1 条不改；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_postest.py` 和 `tests/test_book_dec05_matching.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.avg_comparisons` 改从拟合数据判断变量类型，不再看 `newdata`。处理组子样本 0.214416743834（se 0.0579308）、对照组子样本 0.217233658167（se 0.0583436），与 R 一致 |
| B1 | 已修 | 新增可选的 `sp.match(ratio_order="rounds")`，按 MatchIt `ratio=k` 的轮次规则配对，7 种设定下与 MatchIt 4.7.2 逐对一致。默认规则不变，它本身是合法的贪心算法 |
| B2 | 已修 | `sp.avg_comparisons` 新增 `comparison="lnor"` 和 `"lnoravg"`。`lnoravg` 为 0.88886491742（se 0.249119），与 R 一致 |
| C1 | 不改 | 无放回近邻匹配的 `matched_data` 新增 `_subclass` 列，与 MatchIt 的 `subclass` 一致。同分规则没有加选项：MatchIt 的取法来自其内部排序，不是一条干净的规则，docstring 已写明。同分时保持取数据中第一个，不模仿 MatchIt 依赖内部排序的取法 |
| C2 | 已修 | 新增 `sp.weightit(method="optweight", tols=...)`。与 R optweight 2.0.1 在 7 种情形下（ATE、ATT、ATC、多分类 ATE / ATT、带因子且 min.w=0、精确平衡）权重差不超过 1.2e-14。书中数据（因子写法，tols .01，min.w 0）的 ESS 为 341.2656612069，与 R 相同 |
| C3 | 已修 | ⚠️ correctness fix。原因是书中把 `park_ticket_season` 作为因子传入，WeightIt 对每个水平都编码，包括基准水平，我们原来丢掉了基准水平。现在 `sp.weightit(method="energy")` 补上基准水平，结果不再随基准水平的选择而变。书中数据 ESS 146.9397648，WeightIt 1.7.0 为 146.9401270；剩下的差是 OSQP 提前停止，两边的目标函数值只差 1.8e-15 |
| C4 | 已修 | 加权 KS 原来就有，即 `balance_diagnostics` 的 `ks_stat_weighted`（书中 0.148015）和 `bal_tab` 的 `ks_adj`。新增 `summary_stats["ps_auc_raw"]` 和 `summary_stats["ps_auc_weighted"]`，书中数据为 0.6540816326530612 和 0.4989166366176167，等于 R 精确成对计算的 0.498916636617634。halfmoon 报 0.498973，是它的 `compute_auc` 只按 fpr 重排、打乱了并列点 |
| D | 无需改动 | 均为 R 包或 Stata 一侧的约定，StatsPAI 的做法没有错 |

## 一览

| 编号 | 问题（一句话） | 严重程度 |
|---|---|---|
| A1 | `sp.avg_comparisons(variables="d", newdata=只有 d=1 的行)` 把二元处理当连续变量，比较 d=2 与 d=1 | 算错的数值 |
| B1 | `sp.match(n_matches=k>1, replace=False)` 按处理单位一次配齐 k 个对照，MatchIt 按轮次配对，匹配集合不同 | 中 |
| B2 | `sp.avg_comparisons` 没有 `comparison="lnoravg"`（及 `lnor`），无法得到 g 计算的边际优势比及其标准误 | 中 |
| C1 | `sp.match` 在对照得分完全相同时取数据中第一个，MatchIt 取最后一个；`matched_data` 也没有 `subclass`（配对编号） | 低 |
| C2 | 缺少 `optweight`（最小方差平衡权重，ATE）；`sp.sbw` 相近但每组权重归一到 1 | 低 |
| C3 | `sp.weightit(method="energy")` 的有效样本量 146.80，`WeightIt` 146.94 | 低 |
| C4 | 缺少加权 AUC、按 halfmoon 约定的平衡表（`check_balance`、`check_model_auc(.weights=)`） | 低 |
| D | 不是 StatsPAI 的问题：halfmoon 的 SMD 约定、`propensity::ipw` 的 ATT 标准误、`psmatch2` 的 float 得分、精确拟合 | — |

## A1 `sp.avg_comparisons` 在子样本上把二元处理当成连续变量（算错的数值）

第 13 章用 g 计算求 ATT 与 ATU：结果模型在全部 354 天上拟合，然后 `newdata` 只放处理组（或对照组）的天。R `marginaleffects` 依据模型数据判断 `park_extra_magic_morning` 是 0/1 变量，比较 1 与 0。StatsPAI 依据 `newdata` 判断：处理组里该变量只有一个取值 1，于是当成连续变量，比较 x+1 与 x，即 2 与 1。线性模型里两种对比相同，看不出来；logit 模型里数值就错了。

```python
import numpy as np, statspai as sp
from cirfit import seven_dwarfs          # books/barrett-causal-inference-in-r
d = seven_dwarfs(9)
d["over"] = (d.wait_minutes_posted_avg > 60).astype(float)
t = "park_extra_magic_morning"
m = sp.logit(f"over ~ {t} + regular + value + park_close + park_temperature_high", data=d)
sp.avg_comparisons(m, variables=t, newdata=d[d[t] == 1])
#   contrast "+1"   estimate 0.064300   (= mean(p(t=2) - p(t=1)))
sp.avg_comparisons(m, variables={t: [0, 1]}, newdata=d[d[t] == 1])
#   estimate 0.0729846  std_error 0.0615322
```

```stata
logit over i.park_extra_magic_morning regular value park_close park_temperature_high
margins if park_extra_magic_morning == 1, dydx(park_extra_magic_morning)
* .0729846  (se .0615322)
```

- R：`avg_comparisons(gcomp_bin, variables = "park_extra_magic_morning", newdata = filter(seven_dwarfs_9, park_extra_magic_morning == 1))` 给出 0.0729846（se 0.0615322），与 Stata 相同。
- StatsPAI 返回的 `contrast` 列写着 `+1`，说明走了连续变量的分支；用 0/1 处理组时（`newdata` 只有 0）恰好对比 1 与 0，结果正确（0.0769935），所以只有 ATT 一侧出错，更不容易发现。
- 推测原因：`postestimation/marginaleffects.py` 判断变量类型时只看 `newdata` 的取值个数。
- 建议：变量类型应由拟合时的数据（或模型的设计信息）决定，与 `newdata` 无关；至少在 `newdata` 中二元变量只剩一个取值时给出警告。脚本中已改写为 `variables={t: [0, 1]}`。

## B1 `sp.match` 的 1:k 无放回匹配顺序与 MatchIt 不同（中）

第 8 章：以 logit 尺度的倾向得分做最近邻匹配，`ratio = 4`，以及 `ratio = 2, caliper = 0.2`（标准差单位）。MatchIt 按轮次匹配：先为每个处理单位（按得分从大到小）配第一个对照，再为每个处理单位配第二个，依此类推。`sp.match` 为一个处理单位一次配齐 k 个对照，再处理下一个，后面的处理单位就拿到别的对照。

```python
r = sp.match(d, y="wait_minutes_posted_avg", treat=t, covariates=cov, pscore="lps",
             replace=False, m_order="largest", n_matches=4, estimand="ATT")
# 240 个对照，倾向得分之和 43.221367
```

```stata
nnround park_extra_magic_morning lps, ratio(4) generate(m4)   // 本书 stata/nnround.ado
* 240 个对照，倾向得分之和 43.236466
```

- R `MatchIt::matchit(..., distance = ps_logit_scale, ratio = 4)`：43.236466，与 Stata 一致；`ratio = 2, caliper = 0.2`：R 与 Stata 都是 118 个对照、和 23.644819，StatsPAI 23.577005。
- 1:1 时两种顺序相同，结果一致。
- 建议：增加与 MatchIt 一致的轮次匹配（例如 `match_rounds=True` 或默认如此），并在文档中说明顺序。

## B2 `sp.avg_comparisons` 没有 `lnoravg`（中）

第 13 章：二元结果的 g 计算报告边际优势比 `avg_comparisons(..., comparison = "lnoravg", transform = exp)`。

```python
sp.avg_comparisons(m, variables=t, comparison="lnoravg")
# MethodIncompatibility: comparison must be one of ['difference', 'ratio', 'lnratio',
#   'ratioavg', 'lnratioavg', 'differenceavg']
```

```stata
margins park_extra_magic_morning, post
nlcom ln(_b[1.park_extra_magic_morning]/(1 - _b[1.park_extra_magic_morning])) - ///
      ln(_b[0.park_extra_magic_morning]/(1 - _b[0.park_extra_magic_morning]))
```

- R：OR 1.430326，95% 区间 [0.7715, 2.6517]。StatsPAI 只能用两次 `avg_predictions` 算出点估计 1.430326，没有标准误（两者的协方差拿不到）。
- 建议：补上 `lnor`、`lnoravg`（及 `lnoravgwts`），与 `lnratioavg` 同样用 delta 方法。

## C1 `sp.match` 的同分规则与 MatchIt 相反；没有配对编号（低）

第 11 章：MatchIt 默认（`distance = "glm"`，1:1 最近邻，无放回）。两天对照（2018-02-12 与 2018-11-12）协变量完全相同，得分也相同。MatchIt 把后一个（2018-11-12）配给处理日，`sp.match` 取前一个。于是有一对配对不同，配对样本上的效应估计不同：

| | R / Stata（`nnround.ado` 取最后一个） | StatsPAI |
|---|---|---|
| `lm(wait ~ emm)`，配对样本 | 7.871314（se 3.348902） | 8.097504 |
| 按配对聚类的标准误 | 2.729221 | 2.733792 |

- 这不算错误（同分本无先后），但与 MatchIt 的结果不可比。第 8 章的 `ratio = 2, caliper` 也有一个恰好等距的同分（处理日 2018-07-13 位于两个对照正中间），R 同样取后一个。
- 另外，`matched_data` 只有 psmatch2 式的 `_id`、`_n1` 等列，没有 MatchIt `get_matches()` 的 `subclass`；书中按配对聚类标准误、按配对做 cluster bootstrap，都要自己从 `_n1` 反推配对编号。
- 建议：提供 `ties="last"`（MatchIt）/`"first"` 选项或在文档中写明；`matched_data` 增加 `subclass` 列。

## C2 缺少 `optweight`（低）

第 9 章：`optweight(..., estimand = "ATE", tols = 0.01, min.w = 0)`：在每个协变量的加权均值与全样本均值相差不超过 0.01 标准差的约束下，求方差最小的权重。R 的有效样本量 341.27，一天权重为 0。StatsPAI 没有 `optweight`，`sp.weightit` 的方法只有 `glm`、`cbps`、`ebal`、`energy`。`sp.sbw(estimand="ate", delta=0.01)` 是同类问题，但每组权重归一到和为 1，换算到组样本量后 ESS 为 341.8，也有一天权重为 0。Stata 没有对应命令，未比对。

- 建议：`sp.weightit(method="optweight")`，或让 `sp.sbw` 可以选择权重和等于组样本量，并说明与 `optweight` 的关系。

## C3 能量平衡权重与 WeightIt 有小差异（低）

第 9 章：`WeightIt::weightit(method = "energy", estimand = "ATE")` 的有效样本量 146.940，权重范围 0.0859–6.8716；`sp.weightit(method="energy")` 为 146.799，范围 0.0856–6.8739。差别很小，可能来自优化器收敛精度或 `improved`、`lambda` 的默认值。Stata 没有对应命令，未比对。

## C4 缺少 halfmoon 的平衡诊断（低）

书中用 `halfmoon::check_model_auc(.weights = w_ate)`（加权 ROC 的 AUC，0.5 为完全平衡）、`check_balance()`（SMD、方差比、KS、能量距离）、`ess()`。StatsPAI 有 `sp.ess`（含分组）和 `sp.balance_diagnostics`，但没有加权 AUC，KS 也要自己写。本书脚本中加权 AUC 和加权 KS 都是手写的，结果与 R、Stata 一致（加权 AUC 0.498917，加权 KS 0.148015）。

## D 不是 StatsPAI 的问题

- **halfmoon 的 SMD 约定**：`check_balance` 经 `smd::smd` 计算，分母用的是*未加权*的组内方差（`unwgt.var = TRUE`），分类变量另有约定。即使是未加权的温度 SMD，R 给 −0.156944，按 (m1 − m0)/√((v1 + v0)/2) 算是 −0.156168，未能逐位复现，所以 SMD 只展示、不比对。`sp.balance_diagnostics(sd_denom="unweighted")` 的做法本身没有错。
- **`propensity::ipw` 的 ATT 标准误**：R 2.339212；`sp.ipw(estimand="ATT", se_method="sandwich")` 与 Stata `teffects ipw ..., atet` 都是 2.335906。StatsPAI 与 Stata 一致，差异在 R 包一侧。
- **`psmatch2, noreplacement`**：只能 1 个邻居，而且得分按 float 存储，1:1 匹配结果（对照得分和 12.1011）与 MatchIt、StatsPAI（12.1259）不同，所以 Stata 参照改用 `nnround.ado`。
- **例 6-8 精确拟合**：书中数据的满意度就是三次多项式本身（没有噪声），`update_frequency` 的系数是 0；StatsPAI 约 5e-15，Stata −1.5e-13，相对差无意义。
