# StatsPAI 问题汇总：Bruce E. Hansen《Econometrics》（2022）

本文件汇总用 StatsPAI 复现 Hansen《Econometrics》（Princeton University Press, 2022），并与 Stata 18 MP 逐个数字比对时发现的问题。Stata 代码是作者公开的 do 文件（第 3、4、8、10–12、14–18、20、23–26 章，即全部带 Stata 程序的章节）。其他教材的问题见各自的 `StatsPAI问题汇总-*.md`。

- **StatsPAI 版本**：1.46.6（PyPI）
- **Stata 版本**：18 MP；另用 `kpss`（SSC）。
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量、信息准则、VAR 脉冲响应与方差分解、因子载荷等。相对误差不超过 1e-4 记为一致。
- **Bootstrap**：两边随机数不同，作者的 bootstrap 标准误只在 Python 里展示，不比对。
- **复现时间**：2026-11-29
- **代码与数据**：<https://users.ssc.wisc.edu/~behansen/econometrics/>

## 总体结果

| 章 | 内容 | ✅ | ⚠️ | ❌ |
|---|---|---:|---:|---:|
| 3 | 最小二乘代数、杠杆值、影响点 | 6 | | |
| 4 | HC1–HC3 与聚类标准误 | 10 | | |
| 8 | 约束最小二乘、有效最小距离 | 4 | | |
| 10 | 刀切法、delta 方法 | 10 | | |
| 11 | 主成分与因子分析 | 55 | 1 | |
| 12 | 工具变量、LIML、过度识别、Angrist–Krueger | 37 | | |
| 14 | 时间序列：AR、ADL、Newey–West、Granger | 71 | | |
| 15 | VAR 与结构 VAR | 299 | | |
| 16 | 单位根、KPSS、协整、VECM | 183 | | |
| 17 | 面板：FE、RE、Hausman–Taylor、系统 GMM | 7 | | |
| 18 | 双重差分 | 50 | | |
| 20 | 级数回归（IV） | 4 | | |
| 23 | 非线性最小二乘 | 2 | | 1 |
| 24 | 分位数回归 | 5 | | |
| 25 | logit、probit、平均边际效应 | 4 | | |
| 26 | 条件 logit、嵌套 logit、多项 probit | 5 | 3 | |
| **合计** | 757 项 | **752** | **4** | **1** |

详见 [PARITY.md](books/hansen-econometrics/parity/PARITY.md)。

**没有发现 StatsPAI 算错的数字。** 主要问题是一个很严重的性能缺陷和一个报错缺陷。

---

## A. 结果与 Stata 不一致

无。仅有的差异见文末 D 节。

---

## B. 性能与报错缺陷（建议优先修）

### B1. 二元回归元多时 `sp.regress` 慢到不可用（设计检查的复杂度是 O(m³)）

`core/_design_guardrails.py` 的 `_run()` 为了识别交互项，对每个二元回归元 `c` 遍历其余二元回归元的所有有序对：

```python
for c in list(treatments):
    for a, b in permutations([t for t in treatments if t != c], 2):
        if np.array_equal(arrays[c], arrays[a] * arrays[b]):
```

m 个 0/1 列就是 m³ 次长度为 n 的数组运算。复现（n = 20,000，只放虚拟变量）：

| m（虚拟变量个数） | `sp.regress` | `numpy.linalg.lstsq` |
|---:|---:|---:|
| 25 | 0.47 秒 | 0.005 秒 |
| 50 | 1.8 秒 | 0.012 秒 |
| 100 | 15 秒 | 0.038 秒 |

`coef_only=True` 也不跳过这项检查。Angrist–Krueger（329,509 个观测、180 个工具变量虚拟变量，第 12 章）用单独的 0/1 列写公式时，跑了 7 分钟仍未结束；改写成 `C(qob):C(yob)` 因子项后几秒跑完。

建议：二元列超过一定数量时跳过交互项识别，或先用列和、散列做预筛；`coef_only=True` 时整个设计检查应跳过。

### B2. 时间变量同时是回归元时，`sp.panel(..., cluster=)` 报内部错误

```python
import numpy as np, pandas as pd, statspai as sp
rng = np.random.default_rng(0)
df = pd.DataFrame({"id": np.repeat(np.arange(50), 4), "t": np.tile(np.arange(4), 50)})
df["x"] = rng.normal(size=200); df["y"] = df.x + rng.normal(size=200)
sp.panel(df, "y ~ x + t", entity="id", time="t", method="fe")                 # 正常
sp.panel(df, "y ~ x + t", entity="id", time="t", method="fe", cluster="id")   # ValueError: The column label 't' is not unique.
```

出错位置在 `panel/_ssc.py` 的 `panel_ssc_inference`（`sort_values`）。第 18 章 Card–Krueger 的 `xtreg fte treatment time, fe vce(robust)` 就是这种写法，脚本里改用行号作时间变量绕开。

另外，`sp.panel` 一定要求 `time`，而且要求 (个体, 时间) 不重复；Stata 只 `xtset` 个体变量时没有时间变量，需要自己造一个行号列。

---

## C. 功能缺口

- C1. 条件 logit / 离散选择之后没有按备选项的边际效应（Stata `margins, dydx(x) outcome() alternative()`，第 26 章）。
- C2. 没有 `cmclogit` 的案例变量写法：需要自己生成备选项虚拟变量与案例变量的交互项再用 `sp.clogit`（第 26 章）。
- C3. `sp.panel(method="fe")` 不报告常数项（Stata `xtreg, fe` 报告）。其他教材已记录。
- C4. `sp.panel` 返回结果里因子项的参数名是 `year[1971.0]`，与 `sp.regress` 的 `C(year)[T.1971.0]` 不一致，按名字做联合检验时容易写错（第 18 章）。

---

## D. 差异的原因（都不是 StatsPAI 的错误）

- D1（2 ⚠️，第 26 章）：`cmmprobit` 用 3,000 个 Hammersley 点模拟选择概率，`sp.mprobit` 用数值积分。系数差 1e-4（独立同方差）和 3e-3（非结构化），对数似然 -2017.437 对 -2017.433。
- D2（1 ⚠️，第 26 章）：嵌套 logit 似然面平坦，对数似然到 1e-6 一致，系数差 4e-4。
- D3（1 ⚠️，第 11 章）：接近零的一个因子载荷（-0.035），差 1e-5。
- D4（1 ❌，第 23 章）：回归扭结模型的残差平方和在扭结点处不可导，两个优化器都停在最小值之前。网格搜索的最小值是 3,738.2673，`sp.nls` 是 3,738.2688，Stata `nl` 是 3,738.2706。

---

## 做得好的地方

- `sp.cnsreg(method="emd")` 直接给出第 8 章的有效最小距离估计，与作者用 Mata 写的结果完全一致。
- `sp.xtabond(method="system", time_dummies=True, h=2)` 与 `xtdpd`、`sp.xthtaylor` 与 `xthtaylor`、`sp.mprobit` 的求积与 `cmmprobit` 的 3,000 点模拟都对得上。
- `sp.svar`（短期与长期约束）、`sp.irf`、`sp.varsoc`、`sp.vec`、`sp.johansen` 在第 15–16 章的数百个数字上与 Stata 一致。
