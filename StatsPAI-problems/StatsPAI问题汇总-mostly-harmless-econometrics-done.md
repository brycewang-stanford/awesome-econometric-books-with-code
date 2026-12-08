# StatsPAI 问题汇总：Angrist & Pischke《Mostly Harmless Econometrics》

本文件汇总用 StatsPAI 复现《Mostly Harmless Econometrics》（2009），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。其他教材的问题见 [StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md](StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md)、[StatsPAI问题汇总-causal-inference-mixtape-done.md](StatsPAI问题汇总-causal-inference-mixtape-done.md)和 [StatsPAI问题汇总-mastering-metrics-done.md](StatsPAI问题汇总-mastering-metrics-done.md)。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量、均值、计数和蒙特卡洛汇总统计。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28
- **代码与数据**：MIT 的 [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive) 和 [Angrist Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/angrist-data-archive) 中作者的 do 文件与数据，以及 Autor (2003) 的数据和程序。没有官方代码的表，参考社区版 [vikjam/mostly-harmless-replication](https://github.com/vikjam/mostly-harmless-replication)。

## 1.47.0 复测结果

仍存在 7、已修 0、部分修复 1、撤销 0、未复测 0。没有发现算错的数字。D 节是 Stata、作者代码或数据的问题，没有复测。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| B1 | `sp.regress` 设计检查随二值回归元个数三次方增长 | 仍存在 | 239 个虚拟变量：411 秒（1.46.6 同时段 371 秒，Stata 2.8 秒）；循环代码未改 |
| B2 | 大样本多虚拟变量时比 Stata 慢 | 仍存在 | 59 个虚拟变量 OLS 6.0 秒（1.46.6 5.2 秒，Stata 0.47 秒）；其中约八成是 B1 的检查；`sp.iv`/`sp.liml` 慢约 3–4 倍 |
| C1 | 没有 Moulton 标准误 | 仍存在 | 没有 `sp.moulton`；`vce="moulton"` 报 `MethodIncompatibility: Unknown robust option` |
| C3 | `sp.regress` 不报告 Root MSE | 仍存在 | `diagnostics`、`model_info`、`glance()`、`summary()` 中都没有 |
| C4 | `params` 顺序与公式、Stata 不一致 | 仍存在 | `y ~ x + w + C(s)` 返回 Intercept、`C(s)` 虚拟变量、`x`、`w` |
| C5 | `sp.qreg` 解不唯一时没有提示 | 仍存在 | τ = 0.25 返回 3278（Stata 3298），目标函数值同为 23,366,192.5，无警告 |
| C6 | 几个小的接口问题 | 仍存在 | `loneway` 无 `.icc`/`.rho`；`groups.loc[1]` 仍 `KeyError`；logit/probit 的 `predict` 签名仍打印协方差矩阵 |
| C2 | `nlcom` 不接受 `sureg` 结果，没有联合协方差矩阵 | 部分修复 | 已有带 `方程:变量` 标签的 `params`/`std_errors`；仍没有联合协方差，`nlcom` 两方程之比报 `MethodIncompatibility` |

---

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | 设计检查不再对二值回归元做三重循环。30 万观测、239 个虚拟变量的合成数据上 `sp.regress` 约 34 秒（机器负载很高时测得，原来 270–410 秒）。仍比 Stata 慢 |
| B2 | 部分改善 | `sp.iv` 的投影、共线检查和聚类求和改写，四分之一样本上约快一倍，估计值逐位不变。OLS 的其余差距没有处理 |
| C1 | 已修 | 新增 `sp.moulton(result, data, cluster=, icc="moulton"\|"anova")`，支持 `sp.regress` 和 2SLS。STAR 数据上与 Pischke 的 `moulton.ado` 一致到 4e-9（0.2218、0.2302） |
| C2 | 已修 | `sp.sureg` 结果带联合协方差，`sp.nlcom(s, "[e1]_b[x]/[e2]_b[z]")` 和 `_b[e1:x]` 两种写法都可用，`tidy()` 有置信区间 |
| C3 | 已修 | `diagnostics["Root MSE"]`、`glance()["rmse"]`，加权回归同样有 |
| C5 | 已修 | 解不唯一时警告（"alternate solutions exist"），`model_info["unique_solution"]` 记录。数值不改：同一目标函数值下 Stata、R、StatsPAI 可以各取一个顶点 |
| C6 | 已修 | `loneway(...).icc` / `.rho`；`ttest(by=).group(1)`；logit/probit 的 `predict` 签名不再打印协方差矩阵 |
| C4 | 不改 | `params` 的顺序是公式解析器给出的列顺序，改它会动到所有按位置取系数的现有代码。按名字取系数不受影响 |

## 总体结果

| 章 | 内容 | 与 Stata 一致 |
|---|---|---|
| 2 | 第 13 页 NHIS 表；表 2.2.1–2.2.2 STAR | **37 / 37** |
| 3 | 图 3.1.2–3.1.3 CEF 与分组回归；表 3.3.2–3.3.3 NSW（含 probit 倾向得分筛选） | **157 / 157** |
| 4 | 图 4.1.1；表 4.1.1、4.1.2、4.6.2 出生季度 IV（2SLS、LIML，最多 180 个工具变量，329,509 个观测）；表 4.4.1 JTPA | **168 / 168** |
| 5 | 表 5.2.1 Card–Krueger；表 5.2.2 Card (1992)；图 5.2.3 德国短学年；图 5.2.4 Autor (2003)（州趋势、州聚类） | **193 / 193** |
| 6 | 图 6.1.1、6.1.2（Lee 2008，logit）、6.2.1；表 6.2.1 Maimonides 规则 2SLS（Moulton 标准误） | **655 / 655** |
| 7 | 表 7.1.1 人口普查加权分位数回归；表 7.2.1 JTPA 分位数回归 | **38 / 41**，另 3 项是分位数回归没有唯一解（D2） |
| 8 | 表 8.1.1 稳健标准误蒙特卡洛；表 8.2.1 STAR 的各种聚类标准误（含 CR2/BRL） | **128 / 128** |
| **合计** | | **1,376 / 1,379 ✅ · 2 ⚠️ · 1 ❌** |

**没有发现 StatsPAI 算错的数字。** 第 7 章的 2 个 ⚠️ 和 1 个 ❌ 出在没有协变量的 JTPA 分位数回归上：这时的解不唯一，Stata 和 StatsPAI 取了同一个最优区间的不同端点，两者的目标函数值完全相同（D2）。

问题主要在性能和功能缺口：
- `sp.regress` 有一个设计检查，复杂度是回归元个数的三次方。239 个虚拟变量时它要 271 秒，Stata 只要 2.9 秒（B1）。
- 没有 Moulton 修正（C1）。
- `sp.nlcom` 不接受 `sp.sureg` 的结果（C2）。

另外记录了一个 Stata 的数值问题：表 4.6.2 中 `ivregress liml` 给出错误结果，StatsPAI 是对的（D1）。

---

## A. 结果与 Stata 不一致

无。

---

## B. 性能

### B1. `sp.regress` 的设计检查对二值回归元做 O(k³) 的两两乘积比较，回归元多时极慢 · 严重：高 〔1.47.0：仍存在〕

- **现象**：表 4.6.2 第 5–6 列的第一阶段回归，educ 对 9 个出生年虚拟变量、50 个出生州虚拟变量和 180 个出生季度交互虚拟变量回归，共 239 个回归元，329,509 个观测。`sp.regress` 用了 **271 秒**，Stata `regress` 只要 **2.9 秒**。同样的列放进 `sp.iv` 只要 14 秒。整个第 4 章 StatsPAI 运行 12 分钟，Stata 44 秒。CI 每次推送都要重跑。

| 模型（329,509 个观测） | StatsPAI 1.46.6 | Stata 18 MP |
|---|---:|---:|
| `sp.regress`，59 个虚拟变量，HC1 | 5.6 秒 | 0.5 秒 |
| `sp.iv`，59 个虚拟变量 + 30 个工具变量，HC1 | 8.3 秒 | 2.4 秒 |
| `sp.iv`，59 个虚拟变量 + 180 个工具变量 | 14.3 秒 | 5.8 秒 |
| `sp.liml`，59 个虚拟变量 + 180 个工具变量 | 6.6 秒 | 2.9 秒 |
| **`sp.regress`，239 个虚拟变量（第一阶段）** | **271.3 秒** | **2.9 秒** |
| `sp.test`，180 个约束 | 0.1 秒 | 0.02 秒 |

- **原因**：cProfile 显示 98% 的时间花在 `statspai/core/_design_guardrails.py` 的 `_run()`，估计本身只要 0.25 秒（3 万个观测的子样本，150 个虚拟变量：`regress` 13.2 秒，其中 `np.array_equal` 被调用 330 万次；同一模型 `sp.iv` 0.3 秒）。代码在第 729–734 行：

```python
treatments = [c for c in spec["regressors"] if c not in spec["mains"] and _binary(arrays[c])]
for c in list(treatments):
    for a, b in permutations([t for t in treatments if t != c], 2):
        if np.array_equal(arrays[c], arrays[a] * arrays[b]):
```

  为了识别 `did = treat × post` 这样的交互列，它对每个二值回归元都检查其他二值回归元的所有有序对。k 个虚拟变量时要做 k(k−1)(k−2) 次长度为 N 的乘法和比较：k = 239 时约 1,350 万次，每次 329,509 个元素。随后 `treatments[:_MAX_TREATMENTS]` 截断，但截断发生在循环之后，没有起到限制作用。

- **复现**：

```python
import numpy as np, pandas as pd, statspai as sp, time
rng = np.random.default_rng(0)
n, k = 30000, 150
df = pd.DataFrame(rng.integers(0, 2, (n, k)), columns=[f"d{i}" for i in range(k)])
df["y"] = rng.normal(size=n)
t = time.time(); sp.regress("y ~ " + " + ".join(df.columns[:-1]), data=df); print(time.time() - t)
```

- **建议**：
  - 先截断到 `_MAX_TREATMENTS`，或在二值回归元超过（比如）20 个时跳过这一检查。
  - 只比较 `arrays[c]` 为 1 的行，同时要求 a、b 在这些行上全为 1，先用计数快速排除不可能的组合。
  - 用 `permutations` 枚举有序对是多余的，乘法可交换，用 `combinations` 至少省一半。
  - 设计检查应有开关，例如 `guardrails=False`，大模型可以关掉。

1.47.0 实测：问题仍在。1.47.0 改过 `_design_guardrails.py`（加了年份虚拟变量的判断），但两两乘积循环原样保留，`sp.regress` 也没有关闭检查的参数。2026-11-29 两个版本前后脚计时，Stata 同日重新计时（机器上同时有其他任务，负载约 4–8，秒数只作参考；239 个虚拟变量那一行测时负载在 7–14 之间）：

| 模型（329,509 个观测） | 1.47.0 | 1.46.6（同时段） | Stata 18 MP（同日） |
|---|---:|---:|---:|
| `sp.regress`，59 个虚拟变量，HC1 | 6.0 秒 | 5.2 秒 | 0.47 秒 |
| `sp.iv`，59 个虚拟变量 + 30 个工具变量，HC1 | 8.2 秒 | 6.7 秒 | 2.1 秒 |
| `sp.iv`，59 个虚拟变量 + 180 个工具变量 | 15.9 秒 | 15.9 秒 | 5.8 秒 |
| `sp.liml`，59 个虚拟变量 + 180 个工具变量 | 8.6 秒 | 16.8 秒（另一次两版本都约 21 秒） | 2.7 秒 |
| **`sp.regress`，239 个虚拟变量（第一阶段）** | **411.1 秒** | **371.0 秒** | **2.8 秒** |
| `sp.test`，180 个约束 | 0.11 秒 | 0.09 秒 | 未重测 |

两个版本的系数相同，耗时差别在负载波动范围内。上面的复现代码可直接运行：`sp.regress` 1.47.0 用 75.8 秒、1.46.6 用 81.6 秒，1.47.0 的 cProfile 总计 77.9 秒，其中 `_run` 占 77.7 秒，`np.array_equal` 调用 3,307,800 次（两个版本次数相同）；同样 150 个虚拟变量的 `sp.iv` 只要 1.4 秒。复现代码用随机数据，耗时比正文的普查子样本（13.2 秒）长。

### B2. `sp.regress`/`sp.iv` 在大样本多虚拟变量时比 Stata 慢 3–10 倍 · 严重：中 〔1.47.0：仍存在〕

- 见上表前四行。即使不算 B1，59 个虚拟变量的 OLS 也比 Stata 慢 11 倍（5.6 秒对 0.5 秒）。可能和 B1 同源：59 个出生年和出生州虚拟变量都是二值的，也会进入那个三重循环。修复 B1 后建议复测。

1.47.0 实测：耗时见 B1 的表。对 59 个虚拟变量的 OLS 做 cProfile（总计 9.0 秒），设计检查 `_run` 占 7.2 秒，`np.array_equal` 调用 195,054 次，所以 OLS 这一行主要就是 B1。`sp.iv` 不走这个循环（150 个虚拟变量的模拟例子只要 1.4 秒），它的耗时另有原因，修复 B1 后不会自动解决。

---

## C. 易用性与功能缺口

### C1. 没有 Moulton (1986) 标准误修正 · 严重：中 〔1.47.0：仍存在〕

- **现象**：表 6.2.1（Angrist–Lavy 1999）和表 8.2.1（STAR）用 Moulton 因子修正组内相关：作者的 `mmoulton_post.do` 和 Pischke 的 `moulton.ado`。StatsPAI 有聚类稳健标准误和 CR2，但没有 Moulton 修正。复现时只能用 numpy 手写：本仓库的 `books/mostly-harmless-econometrics/moulton.py`，以及第 8 章的 `pischke_moulton()`。
- **公式**：每个系数的方差乘以 1 + [V(n_g)/n̄ + n̄ − 1] · ρ_e · ρ_x，其中 ρ_e 是残差的组内相关，ρ_x 是该回归元的组内相关，常数项取 ρ_x = 1。2SLS 时用第一阶段拟合值计算 ρ_x。ρ 有两种算法：`loneway` 的 ANOVA 估计，或 Moulton 原式 Σ_g Σ_{i≠k} e_i e_k /(s² Σ n_g(n_g−1))。
- **建议**：增加 `sp.regress(..., vce="moulton", cluster=...)` 和 `sp.iv(..., vce="moulton")`，或独立的 `sp.moulton(result, cluster=, icc="anova"|"moulton")`。可用本书数据核对：表 6.2.1 数学成绩 OLS 0.076 (0.036)，2SLS −0.231 (0.092)；表 8.2.1 0.222 / 0.230。

1.47.0 实测：没有 `sp.moulton`/`sp.mmoulton`；`sp.regress` 和 `sp.iv` 传 `vce="moulton"` 或 `robust="moulton"` 都报 `MethodIncompatibility`，允许值中没有 Moulton；`sp.search_functions("moulton")` 只返回 `loneway`。

### C2. `sp.nlcom` 不接受 `sp.sureg` 的结果，`SURResult` 也不提供联合协方差矩阵 · 严重：中 〔1.47.0：部分修复〕

- **现象**：表 4.1.2 的 Wald 估计是两个方程系数之比，Stata 写作 `sureg (educ z) (lwklywge z)` 加 `nlcom [lwklywge]_b[z] / [educ]_b[z]`。`sp.nlcom(sur, ...)` 报错 `'SURResult' object has no attribute 'params'`。`SURResult` 只有 `params_all`、`se_all`（无标签的 numpy 数组）和 `sigma`，没有跨方程的系数协方差矩阵。只能自己按 Σ ⊗ (X'X)⁻¹ 写 delta 方法，而且这只在各方程回归元相同时成立。
- **建议**：`SURResult` 提供带 `方程:变量` 标签的 `params`、`std_errors` 和完整的 `vcov`，让 `sp.nlcom`、`sp.lincom`、`sp.test` 能直接用，写法如 `"lwklywge:z / educ:z"`。

1.47.0 实测（1.46.6 上下列调用全部失败）：
- 已修的部分：`SURResult` 有 `params`/`std_errors`（标签如 `educ:z`、`lwklywge:z`），`sp.test(sur, "lwklywge:z = 0")`、`sp.regtable(sur)` 和 `sur.tidy()` 可用。
- 仍缺：没有 `vcov`。`sp.nlcom(sur, "_b[lwklywge:z] / _b[educ:z]")`、跨方程的 `sp.lincom` 和 `sp.test` 报 `MethodIncompatibility`（"needs their full covariance matrix"）；建议的写法 `"lwklywge:z / educ:z"` 报 "not a valid expression"，Stata 写法 `[lwklywge]_b[z]` 报 "Unknown coefficient 'z'"。
- 新增的小问题：`sur.tidy()` 的 `conf_low`/`conf_high` 全是 `NaN`。
- 原文漏掉的替代办法（1.46.6 就有）：`j = sp.suest(ak, ["educ ~ z", "lwklywge ~ z"])` 后 `sp.nlcom(j, "_b[lwklywge:z] / _b[educ:z]")` 得 Wald 估计 0.113394、稳健标准误 0.021531。它用三明治协方差，所以与 Stata `sureg` + `nlcom` 的 0.021526（同方差）不同。

### C3. `sp.regress` 不报告 Root MSE · 严重：低 〔1.47.0：仍存在〕

- **现象**：表 7.1.1 要报告 OLS 的 Root MSE（Stata `e(rmse)`）。`sp.regress` 的 `diagnostics`、`model_info` 和 `glance()` 里都没有。用 `pweight` 时还要自己按 Stata 的定义（权重归一到 N 后算 √(Σwe²/(N−k))）计算。
- **建议**：在 `diagnostics` 和 `glance()` 中加入 `rmse`，并在 docstring 写明加权时的定义。

1.47.0 实测：上述几处仍没有 `rmse`（新增的 `result.df_resid` 不是它）。现成的算法是 `np.sqrt(m.data_info["rss"] / m.df_resid)`；用 `weights=` 时 `rss` 按归一到 N 的权重计算，结果与 Stata `pweight` 的定义一致（表 7.1.1 的 1980 年样本得 0.6302119534665975，与 Stata `e(rmse)` 完全相同）。

### C4. 公式中的 `C(...)` 项被排到数值变量前面，系数顺序和公式、和 Stata 都不一致 · 严重：低 〔1.47.0：仍存在〕

- **现象**：`sp.regress("pscore ~ small + regaide + C(schidkn)")` 返回的 `params` 顺序是 Intercept、78 个学校虚拟变量，然后才是 `small`、`regaide`。这是 patsy 的排序规则，但用户按公式顺序读 `params`、`regtable` 时容易出错。本仓库只好把 Stata 命令里的 `i.schidkn` 挪到最前面来对齐。`sp.iv` 也有类似情况：内生变量排在最后，Stata 排在最前。
- **建议**：`params` 按公式书写顺序输出，或至少在文档里写明排序规则。

1.47.0 实测：`y ~ x + w + C(s)` 和 `y ~ x + C(s) + w` 都返回 `[Intercept, C(s)[T.1], C(s)[T.2], C(s)[T.3], x, w]`；`sp.iv("y ~ (x ~ z) + w")` 返回 `[Intercept, w, x]`。

### C5. `sp.qreg` 遇到解不唯一时没有提示 · 严重：低 〔1.47.0：仍存在〕

- **现象**：只有一个二值回归元时，分位数回归等于两组分位数之差。若 τ × 组样本量是整数，相邻两个次序统计量之间的任何值都是最优解。Stata 会提示 "alternate solutions exist"，StatsPAI 不提示，并且和 Stata 取了不同的端点（见 D2）。
- **建议**：检测到退化解（对偶解在边界上）时给出警告，并在文档说明取哪个顶点。

1.47.0 实测：JTPA 男性（N = 5102），`earnings ~ training`：τ = 0.25、0.5、0.75 的系数为 3278、5086、4764（Stata 3298、5084、4689），两组系数的目标函数值相同，没有任何警告，`summary()` 和 docstring 也没有说明。

### C6. 几个小的接口问题 · 严重：低 〔1.47.0：仍存在〕

- `sp.loneway()` 的结果中，`statistic` 是 F 统计量，组内相关系数只能从 `to_dict()["estimates"]["icc"]` 取，没有 `.icc` 或 `.rho` 属性，与 Stata 的 `r(rho)` 不对应。
- `sp.ttest(..., by=)` 的 `groups` 表以字符串 `"1"`、`"2"` 为索引，`groups.loc[1]` 会出 `KeyError`。建议保留分组变量原来的取值和类型。
- 结果对象 `predict()` 的签名把整个协方差矩阵当作默认参数（`_vcov=array([[...]])`），`help(m.predict)` 或 `inspect.signature` 会打印出整块矩阵。

1.47.0 实测：三条都与 1.46.6 相同。`loneway` 的组内相关仍只能从 `to_dict()["estimates"]["icc"]` 取；`ttest(..., by=)` 的 `groups` 索引是 `['1', '2', 'combined']`。第三条需要限定范围：`sp.logit`、`sp.probit` 结果的 `predict` 签名含 `_vcov=array(...)`，`sp.regress` 和 `sp.iv` 结果的签名是干净的。

---

## D. 不是 StatsPAI 的问题（记录在此，供参考）

### D1. 表 4.6.2：年龄用季度数及其平方时，Stata `ivregress liml` 给出错误结果；StatsPAI 是对的

- **现象**：第 2 列控制出生年虚拟变量、年龄（以季度计，约 160–200）和年龄平方（最大约 40,000），工具变量为 qob2、qob3。
  - Stata `ivregress liml` 报告 0.1537 (0.0281)，同时把 `yob39` 和常数项判为共线而删去。实际上它们并不共线。
  - 把年龄换成 (age − 160)/10 及其平方，模型在数学上完全相同。这时 Stata 得到 0.5395 (0.6267)，与书中的 0.539 (0.627) 一致。
  - 第 4、6 列同样受影响：0.306 → 0.081，0.119 → 0.110，修正后都与书一致。2SLS 不受影响。
- **StatsPAI**：`sp.liml` 用原始年龄得 0.5394504，用重新标度的年龄得 0.5394413，相对差 1.7e-5，都正确。
- **处理**：`stata/ch04.do` 改用重新标度的年龄（同一个模型），两边比对均为 ✅。这是 StatsPAI 数值稳定性的又一个正面例子（另见 Mastering 'Metrics 表 6.3）。

### D2. 表 7.2.1 无协变量的分位数回归没有唯一解

- **现象**：τ = 0.25、0.5、0.75 时，训练组有 2,136 人，τ × 2,136 是整数（534、1,068、1,602）。最优解是一个区间，Stata 和 StatsPAI 取了不同端点，例如 τ = 0.25 时 Stata 3,298，StatsPAI 3,278，差值正好是相邻两个次序统计量 4,921 和 4,901 之差。
- **核查**：两组系数下的目标函数值完全相同：23,366,192.5、37,804,048.0、35,305,388.5。标准误一致到 1e-15。带协变量的回归（书中报告的那组）两边完全一致。
- **处理**：比对结果保留 ⚠️ / ❌，`PARITY_NOTES` 中说明原因。

### D3. 作者代码与数据中的陷阱

- `page13.do` 写的是 `phospy`，数据中的变量是 `phospyr`，Stata 接受无歧义缩写。
- `mc_robust.do` 由 HC1 换算 HC0 时写成 `df*_se[x]/n`，应为 `sqrt(df/n)*_se[x]`。本仓库按正确公式换算。
- 社区版 `Table 4-1-1.do` 的第 7、8 列命令完全相同，第 8 列漏了年龄控制；`Table 4-6-2.do` 依赖 `ivreg2`。本仓库改用内置 `ivregress`，并显式写出虚拟变量。
- `graderep.do` 用的是 Stata 5 的 `for` 和 `reshape groups/vars/cons` 语法，已改写为现代语法，结果不变。
- Card–Krueger 数据中 `SHEET` 编号有重复，堆叠成面板时按行号编号。
- `final5.dta` 的 `c_size` 存为 int16，pandas 里 `c_size**2` 超过 32,767 会溢出回绕。这是复现时自己踩的坑，与 StatsPAI 无关，记在这里提醒以后的脚本。
- `brl.ado` 把常数项命名为 `constant`（不是 `_cons`），导出比对时需单独处理。

### D4. 数据来源

- 表 5.2.3（Besley–Burgess 2004）的数据链接（LSE STICERD）已失效，返回 HTML 页面，未纳入。
- Autor (2003) 数据来自 Autor 数据库的 Dropbox 链接，包内附 Autor 自己的 Table 7 程序。
- `jtpa.raw` 没有变量名，列含义取自 Abadie–Angrist–Imbens 的 `qeffectsfinal.m`。
- 公开的 STAR 数据没有班级编号，`krueger.do` 按学校、班型和教师特征推断。因此表 2.2.1–2.2.2 与书相差几个百分点（如小班效应 4.75 对书中 4.82），表 8.2.1 则与书完全一致。
- 表 8.1.1 和图 6.1.1 的随机数由 `mhe_data.py` 用固定种子生成一次，Stata 读同一份文件。表 8.1.1 每个面板 2,000 次重复（作者程序用 10,000 次），为的是控制 CI 时间。
