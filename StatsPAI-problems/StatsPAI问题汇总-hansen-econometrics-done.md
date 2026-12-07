# StatsPAI 问题汇总：Bruce E. Hansen《Econometrics》（2022）

本文件汇总用 StatsPAI 复现 Hansen《Econometrics》（Princeton University Press, 2022），并与 Stata 18 MP 逐个数字比对时发现的问题。Stata 代码是作者公开的 do 文件（第 3、4、8、10–12、14–18、20、23–26 章，即全部带 Stata 程序的章节）。其他教材的问题见各自的 `StatsPAI问题汇总-*.md`。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP；另用 `kpss`（SSC）。
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量、信息准则、VAR 脉冲响应与方差分解、因子载荷等。相对误差不超过 1e-4 记为一致。
- **Bootstrap**：两边随机数不同，作者的 bootstrap 标准误只在 Python 里展示，不比对。
- **复现时间**：2026-11-29
- **代码与数据**：<https://users.ssc.wisc.edu/~behansen/econometrics/>

## 1.47.0 复测结果

仍存在 6、已修 0、部分修复 0、撤销 0、未复测 0。16 章脚本在 1.47.0 上重跑，仍是 752 ✅ · 4 ⚠️ · 1 ❌。
D 节（D1–D4）不是 StatsPAI 的错误，不列入下表；重跑后这几处差异没有变化。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| B1 | 二元回归元多时 `sp.regress` 的设计检查为 O(m³) | 仍存在 | n = 20,000、m = 100：19.5 秒（`coef_only=True` 18.5 秒），`lstsq` 0.046 秒；同时段 1.46.6 为 18.9 秒 |
| B2 | 时间变量兼作回归元时 `sp.panel` 聚类/稳健标准误报内部错误 | 仍存在 | `ValueError: The column label 't' is not unique.`（`cluster=`、`robust=`；`fe` / `re` / `pooled`） |
| C4 | `sp.panel` 与 `sp.regress` 的因子项参数名不一致 | 仍存在 | `t[1]` 对 `C(t)[T.1]`；对 panel 结果检验 `C(t)[T.1] = 0` 报 `Unknown coefficient` |
| C3 | `sp.panel(method="fe")` 不报告常数项 | 仍存在 | `params` 只有 `x` |
| C1 | 离散选择模型后没有按备选项的边际效应 | 仍存在 | `clogit` 后 `sp.margins` 报 `MethodIncompatibility`；`mprobit` 后报 `'air' is not in the data` |
| C2 | 没有 `cmclogit` 的案例变量写法 | 仍存在 | `sp.clogit(case_vars=, alt=, base=)` 为 `TypeError` |

## 处理结果（StatsPAI main，2026-12-02）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | 交互项识别改用一个 Gram 矩阵判断，结论与原来逐个三元组比较完全相同（200 组随机设计逐一核对）。n = 20,000、m = 100：19.5 秒 → 首次 1.2 秒、再次 0.44 秒。二元列超过 400 个时跳过这一步 |
| B2 | 已修 | 时间变量兼作回归元时 `cluster=` / `robust=` 正常，标准误与换一个同值列名时相同。另外 `fe`、`re`、`be`、`pooled` 不再要求 `time=`（对应 `xtset id`） |
| C3 | 已修 | `model_info["constant"]` 给出 `xtreg, fe` 的常数项及标准误（经典和按个体聚类两种），`model_info["r2_adj_lsdv"]` 是 `areg` 的调整 R²。与 Stata 18 一致到 1e-11。`params` 仍只有斜率 |
| C4 | 已修（2026-11-29，26c2d19cb） | `sp.panel` 的因子项现在叫 `C(t)[T.1]`，与 `sp.regress` 相同 |
| C1 | 已修 | `sp.margins` 现在能接 `sp.clogit(alt=)` 的结果，给出各备选项选择概率的边际效应。与 Stata 18 `margins` 一致，预测边际 .18 / .56 / .26（SE .0207881 / .0259420 / .0234542），`dydx(cost)` 的 9 格全部一致，例如 bus#bus −.035795227（SE .00473073） |
| C2 | 已修 | `sp.clogit` 新增 `alt=`、`case_vars=`、`base=` 和 `alt_constants=`，对应 `cmclogit` 的个案变量写法。与 Stata 一致，cost −.27610513（SE .0356823），car:income .56666354 |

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

详见 [PARITY.md](../books/hansen-econometrics/parity/PARITY.md)。

**没有发现 StatsPAI 算错的数字。** 主要问题是一个很严重的性能缺陷和一个报错缺陷。

---

## A. 结果与 Stata 不一致

无。仅有的差异见文末 D 节。

---

## B. 性能与报错缺陷（建议优先修）

### B1. 二元回归元多时 `sp.regress` 慢到不可用（设计检查的复杂度是 O(m³)）〔1.47.0：仍存在〕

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

1.47.0 实测：上面的循环原样还在。两个版本前后紧接着计时（机器同时有别的任务，数字是近似值）：

| m | 1.47.0 | 1.47.0 `coef_only=True` | 1.46.6 | 1.46.6 `coef_only=True` | `lstsq` |
|---:|---:|---:|---:|---:|---:|
| 25 | 0.23 秒 | 0.23 秒 | 0.26 秒 | 0.24 秒 | 0.006 秒 |
| 50 | 2.2 秒 | 2.2 秒 | 1.9 秒 | 1.9 秒 | 0.018 秒 |
| 100 | 19.5 秒 | 18.5 秒 | 18.9 秒 | 20.2 秒 | 0.046 秒 |

m = 50 的剖析里，2.06 秒中 2.01 秒在 `check_design`。Angrist–Krueger 用单独 0/1 列的那次 7 分钟运行没有重跑。

### B2. 时间变量同时是回归元时，`sp.panel(..., cluster=)` 报内部错误〔1.47.0：仍存在〕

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

1.47.0 实测：同样的 `ValueError`（`panel/_ssc.py` 的 `panel_ssc_inference`）。触发范围比标题大：`robust="robust"`、
`robust=True` 以及 `method="re"` / `"pooled"` 加 `cluster="id"` 也一样报错（1.47.0 新增的 `robust=True` 写法同样中招）。
不给 `time` 仍报 `missing: time`；(个体, 时间) 重复仍被拒绝。

---

## C. 功能缺口

- C1. 条件 logit / 离散选择之后没有按备选项的边际效应（Stata `margins, dydx(x) outcome() alternative()`，第 26 章）。〔1.47.0：仍存在〕

  1.47.0 实测：`sp.margins` / `sp.avg_slopes` 对 `clogit` 结果报 `the prediction scale of this model (link=None) is not supported`；对 `mprobit` 结果报 `margins: 'air' is not in the data`（这条报错本身也看不懂）。
- C2. 没有 `cmclogit` 的案例变量写法：需要自己生成备选项虚拟变量与案例变量的交互项再用 `sp.clogit`（第 26 章）。〔1.47.0：仍存在〕

  1.47.0 实测：`sp.clogit` 没有 `case_vars` / `alt` / `base`（`sp.mprobit` 有）；`sp.from_stata` 对 `cmclogit`、`asclogit` 返回 unsupported。
- C3. `sp.panel(method="fe")` 不报告常数项（Stata `xtreg, fe` 报告）。其他教材已记录。〔1.47.0：仍存在〕
- C4. `sp.panel` 返回结果里因子项的参数名是 `year[1971.0]`，与 `sp.regress` 的 `C(year)[T.1971.0]` 不一致，按名字做联合检验时容易写错（第 18 章）。〔1.47.0：仍存在〕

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
