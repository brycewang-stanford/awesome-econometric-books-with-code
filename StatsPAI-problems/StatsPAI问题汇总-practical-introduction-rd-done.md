# StatsPAI 问题汇总：Cattaneo, Idrobo & Titiunik《A Practical Introduction to Regression Discontinuity Designs》

本文件汇总用 StatsPAI 复现 Cattaneo、Idrobo、Titiunik 的两本 RD 小册子（*Foundations*，2020；*Extensions*，2024），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。其他教材的问题见 [StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md](StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md)、[StatsPAI问题汇总-causal-inference-mixtape-done.md](StatsPAI问题汇总-causal-inference-mixtape-done.md)、[StatsPAI问题汇总-mastering-metrics-done.md](StatsPAI问题汇总-mastering-metrics-done.md) 和 [StatsPAI问题汇总-mostly-harmless-econometrics-done.md](StatsPAI问题汇总-mostly-harmless-econometrics-done.md)。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP。作者的包用当前最新版：rdrobust 11.1.1（2026-10-01）、rddensity 3.0（2026-05-27）、lpdensity 3.0.1、rdlocrand 3.0（2026-10-04）、rdmulti。
- **比对方法**：
  - `tools/compare.py` 逐项比较。每个 `rdrobust` 例子比较 8 个数：常规估计及其标准误、偏差校正估计及稳健标准误、两侧的 `h` 和 `b`、两侧的有效样本数。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
  - 置换检验的 p 值和 Fisher 置信区间是蒙特卡洛数：Stata 和 NumPy 的随机数不同，不可能完全相同。p 值相差在 3 个蒙特卡洛标准误以内、区间端点相差在 3 个网格步长以内的记为 🎲，超出的记为 ❌。
- **交叉核对**：每个不一致都用作者的官方 Python 包核对过，分清是哪一方的问题。用到的版本：rdrobust 2.1.1（与 Stata 11.1.1 同时发布）、rdrobust 2.0.0、rdlocrand 3.0。
- **复现时间**：2026-11-28
- **代码与数据**：作者的复现仓库 [CIT_2020_CUP](https://github.com/rdpackages-replication/CIT_2020_CUP) 和 [CIT_2024_CUP](https://github.com/rdpackages-replication/CIT_2024_CUP)。

## 1.47.0 复测结果

仍存在 8、已修 0、部分修复 0、撤销 1、未复测 0。

1.47.0 没有改动 `statspai/rd/` 下的任何文件。A、C 两节的复现在 1.46.6 和 1.47.0 上输出完全相同；RD 全书比对两个版本都是 288 ✅ · 14 ⚠️ · 19 ❌ · 44 🎲。D 节是 Stata、rdlocrand 或作者代码的问题，没有复测。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| A2 | 初始带宽的 IQR 用 1 型分位数 | 仍存在 | `demvoteshlag2`：h = 16.749265（Stata 16.754871），常规估计 1.000245（Stata 1.000772）；9 个例子仍不一致 |
| A3 | `rdwinselect` 有并列值时窗口与 rdlocrand 不同 | 仍存在 | 第 1 个窗口 0.04（11/17），第 6 个 0.13000015（58/55，rdlocrand 是 0.13000107、63/56），推荐窗口 `None` |
| A1 | 带宽选择没有跟进 rdrobust 11.1.1 / 2.1.1 | 仍存在 | `lpop1994`：h = 13.3200483（Stata 13.3204035），偏差校正估计 0.000371（Stata 0.000380）；8 个例子仍不一致 |
| A4 | `rdrandinf` 的 TSLS 标准误是 HC1，`vce` 不起作用 | 仍存在 | p = 0.038354（Stata 0.036737）；`vce="hc1"/"hc2"/"hc3"` 结果相同，`"hc0"` 报 `MethodIncompatibility` |
| C2 | `rdrobust`/`rdbwselect` 缺少 5 个 rdrobust 选项 | 仍存在 | `scaleregul`、`stdvars`、`bwcheck`、`bwrestrict`、`nnmatch` 逐个传入都报 `TypeError` |
| C4 | `rdrobust` 的主估计是偏差校正估计 | 仍存在 | `.estimate` = 2.983240，常规估计 3.019526 |
| C5 | `rdmc`/`rdwinselect`/`rdrandinf` 字段与接口易误用 | 仍存在 | `se` = `se_robust` = 0.046747，却与常规 `estimate` 并列；`ci=(alpha, 网格)` 仍报 NumPy 的 "setting an array element with a sequence" |
| C1 | `rdplot` 没有 `support()` | 仍存在 | `TypeError: rdplot() got unexpected keyword argument(s): 'support'` |
| C3 | `rdms(xnorm=)` 不返回合并估计 | 撤销 | 原结论有误：合并估计在 `pooled_estimate`/`pooled_se`/`pooled_ci`，`summary()` 有 "Pooled" 行（1.46.6 也是如此） |

---

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_rd_practical.py`。参考实现只做黑盒比对（R rdrobust 4.0.0、Stata rdrobust 11.1.1 与 rdlocrand 3.0、Python rdrobust 2.1.1），没有读 GPL 源码。

| 编号 | 结果 | 说明 |
|---|---|---|
| A2 | 已修 | 初始带宽的 IQR 改用 2 型分位数。parity 样本上的输出逐位不变，每侧样本量是 4 的倍数的数据会变。`demvoteshlag2` 现在 h = 16.754871、常规估计 1.000772，与 Stata 相同 |
| A1 | 加选项，默认不变 | `rdrobust_version="4.1.1"`（别名 `"11.1.1"`、`"2.1.1"`）启用新版的三处约定。默认仍是 `"4.0.0"`：Track A 的 golden 锚在 R 4.0.0 / Stata 10.0.0 上，带宽差 5.5e-8，过不了 1e-9 的复现门槛。是否整体换锚留给作者决定 |
| C2 | 已修 | `sp.rdrobust`、`sp.rdbwselect` 接受 `nnmatch`、`scaleregul`、`bwcheck`、`bwrestrict`、`stdvars`（`stdvars` 默认 `False`，与 4.0.0 一致） |
| A3 | 部分修复 | 书上例子的默认 10 个窗口此前已全部一致。⚠️ 停止规则改为与 rdlocrand 3.0 相同，某一侧当前位置之外只剩不超过 wobs 个观测时就停，原来在恰好剩 wobs 个时多给一个窗口。无并列的数据现在与 Stata 一致（4 个窗口，最后一个 2.9484121，25/25），160 个有并列的合成序列里 113 个一致。其余 47 个差在内部的推进规则，试过的 6 种规则都对不上，局部特征相同的数据在 Stata 里会走出不同的推进，说明它还依赖 Stata 的内部状态。负责人已决定按此在 docstring 记录，不再追 |
| A4 | 已修，默认不变 | `vce="hc0"/"hc1"/"hc2"/"hc3"` 在 fuzzy TSLS 中生效，`vce="hc0"` 是 Stata 的口径。书上的例子 `vce="hc0"` 给 p = 0.036737，与 Stata 相同。默认仍是 HC1（R rdlocrand，p = 0.038354），因为 R 与 Stata 的 rdlocrand 在这里本来就不一致（D3） |
| C1 | 已修 | `sp.rdplot(support=(lo, hi))` |
| C5 | 部分修复 | 此前 `rdmc` 的行已新增 `ci_robust`、`estimate_conventional`、`inference` 等字段。现在走了弃用的第一步，读取 rdmc / rdms 稳健行的 `row["se"]` 会发 `DeprecationWarning`，数值不变；rdms 的行新增 `se_conventional` 和 `ci_conventional`；`summary()` 和 DataFrame 输出不触发警告。把 `se` 改成与 `estimate` 同口径要等下一个小版本，并在 MIGRATION.md 登记 |
| C4 | 不改，补文档 | `.estimate` 是偏差校正估计，Returns 写明常规估计在 `model_info["conventional"]` |
| C3 | 无需处理 | 已撤销 |

## 总体结果

| 文件 | 内容 | ✅ | 🎲 | ⚠️ | ❌ |
|---|---|---:|---:|---:|---:|
| ch02 | *Foundations* §2：图 3、表 1（Meyersson 2014） | 3 | | | |
| ch03 | §3：RD 图，代码段 1–7，表 2 | 7 | | | 1 |
| ch04 | §4：连续性方法，代码段 8–28 | 23 | | | |
| ch05 | §5：协变量、密度检验、安慰剂断点、甜甜圈，表 4–6 | 48 | | 1 | 2 |
| ch06 | §2–§5 全部用参议院数据重跑 | 86 | | 8 | 1 |
| ch12 | *Extensions* §2：局部随机化 | 37 | 18 | | 3 |
| ch13 | §3：模糊 RD（Ser Pilo Paga） | 24 | 11 | 4 | 10 |
| ch14 | §4：离散驱动变量 | 36 | 15 | | 2 |
| ch15 | §5：多断点（rdmc） | 16 | | 1 | |
| ch16 | §5：多驱动变量、地理 RD（rdms） | 8 | | | |
| **合计** | 365 个例子 | **288** | **44** | **14** | **19** |

33 个 ⚠️/❌ 全部查清了原因：

| 原因 | 个数 | 条目 |
|---|---:|---|
| StatsPAI 的带宽选择停在 rdrobust 2.0.0，没有跟进 rdrobust 11.1.1 / 2.1.1 的修改 | 8 | A1 |
| StatsPAI 的初始带宽用 1 型分位数算 IQR，rdrobust 用 2 型 | 9 | A2 |
| `sp.rdwinselect` 在驱动变量有并列值时，构造的窗口和 rdlocrand 不同 | 9 | A3 |
| `rdrandinf, fuzzy(tsls)` 的 2SLS 标准误：StatsPAI 用 HC1，Stata 用 HC0 | 1 | A4 |
| `sp.rdplot` 没有 `support()` 选项 | 1 | C1 |
| **Stata 一方的问题**：Stata 18 的 `permute` 改了双侧 p 值的定义 | 5 | D1 |

在内存里把 A1 的第一条和 A2 改掉（不改 StatsPAI 仓库），一致的例子从 288 个变成 300 个。

**StatsPAI 的速度是这本书的亮点。** 全书 10 章在 StatsPAI 里约 10 秒跑完，Stata 约 3.3 分钟。*Extensions* §2 的两个 Fisher 置信区间要在 401 个网格点上各做 1,000 次置换：Stata 每个要 1 分钟，StatsPAI 不到 1 秒。

---

## A. 结果与 Stata 不一致

### A1. 带宽选择没有跟进 rdrobust 11.1.1 / 2.1.1（2026 年 10 月）的修改 · 严重：中 〔1.47.0：仍存在〕

- **现象**：
  - *Foundations* §5 对 `lpop1994` 的 `rdrobust`（代码段 29、表 4）：

    | | `h` | `b` | 常规估计 | 偏差校正估计 |
    |---|---:|---:|---:|---:|
    | StatsPAI | 13.3200483 | 21.3684192 | 0.012452 | 0.000371 |
    | Stata 11.1.1 | 13.3204035 | 21.3690125 | 0.012460 | 0.000380 |

    带宽只差 2.7e-5，但偏差校正估计接近 0，相对差放大到 2%。
  - *Extensions* §3 的第一阶段 `rdrobust D X1`：h 为 18.51006，Stata 为 18.50905。§3 的协变量和 §5 的多断点也一样，差 1e-5 到 8e-4。
- **原因**：核对作者的官方 Python 包后结论很清楚。StatsPAI 与 rdrobust 2.0.0 完全一致，到 1e-10：lpop1994 的 h 是 13.32004828，`D X1` 的 h 是 18.51006375。Stata 11.1.1 与同时发布的 Python rdrobust 2.1.1 一致：13.32040349 和 18.50904865。2.1.1 的 [CHANGELOG](https://github.com/rdpackages/rdrobust/blob/master/CHANGELOG.md) 里有三处改动影响带宽：
  1. 第一步 pilot 带宽 `h_B` 等于每侧的取值范围。现在乘以 `1 + sqrt(eps)`，让最远的那个观测保留正的核权重；以前它的三角核权重是 0，被排除在外，最近邻方差的匹配也随之改变。
  2. `bwcheck` 下限也乘以 `1 + sqrt(eps)`。StatsPAI 用的是 `+ 1e-8`（`_cct_bandwidth.py` 的 `_FLOOR_EPS`），与 2.0.0 相同。
  3. `stdvars` 的默认值改成了开：先把 x 和 y 标准化，再选带宽。
- **验证**：在内存里给 StatsPAI 打上第 1 条补丁，lpop1994 的带宽变成 13.320403488775，`b` 变成 21.369012508，与 Stata 一模一样；*Foundations* 全部 `rdrobust` 例子都一致。

  补丁只改 `cct_bandwidth()` 的第一次 `_stage` 调用：

  ```python
  # _cct_bandwidth.py，cct_bandwidth() 中
  pad = 1 + np.sqrt(np.finfo(float).eps)
  d_left, d_right = stage(q + 1, q + 1, q + 2, range_l * pad, range_r * pad)
  ```

  有质量点的数据（*Extensions* §3、§5）只改第 1 条还不够。官方 2.1.1 在 `stdvars=False` 时给出 18.50942，与 2.0.0 的 18.51006 和 2.1.1 默认的 18.50905 都不同，可见第 2、3 条也起作用。
1.47.0 实测：`lpop1994` 和 `D X1`（h = 18.51006375）的数字与 1.46.6 相同；`_FLOOR_EPS` 仍是 1e-8，第一步 pilot 带宽没有乘 `1 + sqrt(eps)`，`stdvars=` 报 `TypeError`。另有一处更正：2026-11-29 用 Stata rdrobust 11.1.1 重跑 `rdrobust D X1`，默认 h = 18.50934589（与 `parity/stata_results/ch13.csv` 一致），`stdvars(off)` 时 h = 18.50942365。上文写的 Stata 18.50905 有误，应为 18.50935，与 StatsPAI 相差约 7e-4；同处引用的 Python 2.1.1 默认值 18.50904865 本次没有重跑。在 1.47.0 上重做内存补丁（只做第 1 条），`lpop1994` 得 h = 13.320403488775、b = 21.369012508，仍与 Stata 一致。

- **建议**：
  - 移植 2.1.1 的三处改动。
  - 给 `sp.rdrobust` 和 `sp.rdbwselect` 加 `stdvars` 参数，默认 `True`，与 Stata 11 一致。
  - 在文档里写明对标的是 rdrobust 哪个版本。现在 docstring 写的是 "black box: rdrobust 4.0.0"（R）。

### A2. 初始带宽的 IQR 用了 1 型分位数，rdrobust 用 2 型 · 严重：中 〔1.47.0：仍存在〕

- **现象**：参议院数据上，有 9 个例子的带宽与 Stata 差 1e-4 到 3e-3。例如 `rdrobust demvoteshlag2 X`：

  | | `h` | 常规估计 | 右侧有效样本 |
  |---|---:|---:|---:|
  | StatsPAI | 16.749265 | 1.000245 | 309 |
  | Stata | 16.754871 | 1.000772 | 310 |

  这一类例子与 rdrobust 的版本无关：官方 2.0.0 和 2.1.1 都给出 16.7549。
- **原因**：`_pilot_bandwidth()` 用 `np.quantile(x, 0.75, method="inverted_cdf")` 计算 IQR，即 1 型分位数，docstring 也写着 "The IQR uses the inverse-CDF sample quantile"。rdrobust 三种语言都用 2 型分位数：R 的 `quantile(x, type = 2)`，Python 的 `quantile_type2()`。N·p 是整数时，2 型取两个相邻次序统计量的平均，1 型只取一个。所以 N 是 4 的倍数时两者不同。出问题的 3 个样本是 N = 1308、1380、1288，都能被 4 整除；Meyersson 的 N = 2629 不能，所以 *Foundations* §2–§5 没有受影响。
- **验证**：在内存里把 `method="inverted_cdf"` 改成 `method="averaged_inverted_cdf"`（即 2 型），这 9 个例子全部与 Stata 一致。
- **建议**：改这一行，并更正 docstring。大约四分之一的样本量会触发这个问题，与数据本身无关。

1.47.0 实测：`_cct_bandwidth.py` 仍用 `method="inverted_cdf"`；`demvoteshlag2` 的 h = 16.749265、常规估计 1.000245、右侧有效样本 309，与上表 StatsPAI 一行相同。内存里改成 `averaged_inverted_cdf` 后得 h = 16.754871、右侧 310，与 Stata 一致。

### A3. `sp.rdwinselect` 在驱动变量有并列值时，构造的窗口和 rdlocrand 不同 · 严重：中 〔1.47.0：仍存在〕

- **现象**：*Extensions* §3 代码段 11，`rdwinselect X1 $covariates`：

  | | 第 1 个窗口 | 窗口内左/右观测数 | 第 2 个窗口 |
  |---|---:|---:|---:|
  | rdlocrand（Stata、Python 3.0） | 0.0400006 | 14 / 17 | 0.0699988 |
  | StatsPAI | 0.04 | 11 / 17 | 0.05 |

  此后两列窗口完全不同。作者选定的窗口 0.13000107 是 rdlocrand 的第 6 个窗口，不在 StatsPAI 的列表里。这一处有 9 个 ❌：窗口表本身、推荐窗口，以及 7 个因窗口不同而不同的平衡检验 p 值。
- **原因**：
  - 这个驱动变量有近似重复的取值。−0.04000061 和 −0.04000000 本来是同一个 0.01 步长的分数，存成 float 后产生了误差。
  - rdlocrand 三种语言都用 `findwobs_sym()`（Stata 的 `rdlocrand_functions.do`，Python 的 `rdlocrand_fun.py`），从断点往外一组一组地吞并相同取值，并从每组的外端计数。所以达到 `obsmin = 10` 时会多走一组：左侧本来在 −0.04 处就有 11 个观测，它还要走到 −0.0400006，得到 14 个。
  - StatsPAI 取的是"每侧至少有 10 个观测的最小窗口"。这符合文档字面的意思，但和三个官方实现都不一样。
- **验证**：官方 Python rdlocrand 3.0 的 `rdwinselect` 输出的窗口和观测数与 Stata 完全相同：14/17、21/27、28/34、44/43……第 6 个窗口是 0.130001，观测数 63/56。
- **建议**：移植 `findwobs()` 和 `findwobs_sym()` 的分组递进规则（`dups` 计数）。如果要保留现在的定义，可以加一个选项，并在文档里说明它与 rdlocrand 不同。

1.47.0 实测：前 7 个窗口（左/右观测数）为 0.04（11/17）、0.0500002（16/24）、0.0700006（28/34）、0.0900011（43/41）、0.1199986（52/49）、0.1300002（58/55）、0.14（72/60）。第 6 个窗口的端点接近 0.13，但不是 rdlocrand 的 0.13000107，观测数也不同。注意 `rdwinselect` docstring 的 Notes 写着窗口序列和观测数与 rdlocrand 1.0、3.0 一致到 1e-9（"mass-point windows included"），本例不成立，修代码时应一并更正或补测试。

### A4. `sp.rdrandinf(fuzzy_stat="tsls")` 的 2SLS 标准误是 HC1，Stata 是 HC0；`vce` 参数不起作用 · 严重：低 〔1.47.0：仍存在〕

- **现象**：*Extensions* 代码段 14，`rdrandinf Y X1, wl(-0.13000107) wr(0.13000107) fuzzy(D tsls)`。2SLS 估计 0.298611 两边相同；大样本 p 值 StatsPAI 是 0.038354，Stata 是 0.036737。
- **原因**：
  - Stata 的 rdrandinf 用 `ivregress 2sls ..., robust`，即 HC0。Python 的 rdlocrand 用 linearmodels 的 `cov_type="robust"`，也是 HC0。
  - R 的 rdlocrand 用 `sandwich::vcovHC(type = "HC1")`。StatsPAI 跟的是 R。HC0 的标准误乘以 sqrt(119/117) 正好得到 StatsPAI 的 p 值。
  - 传 `vce="hc1"`、`"hc2"`、`"hc3"`，结果都不变。
- **验证**：`sp.iv("Y ~ 1 + (D ~ T)", data=窗口内样本, robust="hc0")` 给出 p = 0.0367371，与 Stata 一模一样。
- **建议**：默认用 HC0，与 Stata 和 Python 的 rdlocrand 一致；或者让 `vce` 在 `p=0` 的 TSLS 中生效。另外在文档里写明这个差异。rdlocrand 3.0 的 CHANGELOG 说三种语言"保留各自原有的方差默认值"，所以 rdlocrand 自己各语言就不一致（D3）。

1.47.0 实测：估计 0.298611，p = 0.038354；`sp.iv(..., robust="hc0")` 在窗口内 119 个观测上给 p = 0.036737。`vce` 的默认值是 `"hc3"`，`"hc0"` 不在允许值中（报 `MethodIncompatibility`）。docstring 写的是 `p = 0` 时忽略 `vce`、标准误为 HC2；但 `fuzzy_stat="tsls"` 实际用 HC1（内部 `_tsls_wald`），文档应写明。

---

## B. 性能

1.47.0 实测：结论不变。2026-11-29 交替各跑两次全书 10 章（`tools/compare.py` 带章节参数，含 Python 启动和画图），1.47.0 用 17.3、18.0 秒，1.46.6 用 17.7、18.1 秒，没有差别。当时机器上有其他任务（负载约 6–7），所以比下表的秒数大。

没有发现问题。StatsPAI 在这本书上比 Stata 快得多：

| 任务 | StatsPAI 1.46.6 | Stata 18 MP |
|---|---:|---:|
| 全书 10 章（365 个例子） | 约 10 秒 | 约 195 秒 |
| Fisher 置信区间：401 个网格点 × 1,000 次置换（代码段 4、6） | 不到 1 秒 | 每个约 60 秒 |
| ch16：两次 `rdms`（各三个边界点）加三次 `rdrobust`，574,269 个观测 | 4.5 秒 | 单次 `rdms` 约 12 秒 |

---

## C. 易用性与功能缺口

### C1. `sp.rdplot` 没有 `support()` 选项 · 严重：低 〔1.47.0：仍存在〕

*Foundations* 表 2 用 `rdplot Y X, nbins(20 20) genvars support(-100 100)` 把 40 个箱子铺满胜选差距的整个取值范围 [−100, 100]，每箱 5 个百分点。StatsPAI 只能按观测到的范围划分：右侧最大值是 99.05，所以每箱 4.95。左半张表完全一致，相对误差 1e-10；右半张表不同。建议加 `support=(lo, hi)`。

1.47.0 实测：签名中没有 `support`，传 `support=(-100, 100)` 报 `TypeError`；分箱仍覆盖 [−100, 99.05101]。

### C2. `sp.rdrobust` 和 `sp.rdbwselect` 不接受 `scaleregul`、`stdvars`、`bwcheck`、`bwrestrict`、`nnmatch` · 严重：中 〔1.47.0：仍存在〕

*Foundations* 代码段 20 用 `scaleregul(0)`，即去掉正则项。StatsPAI 内部的 `cct_bandwidth()` 支持 `scaleregul`，公开接口却没有。复现时只能先调私有函数 `statspai.rd._cct_bandwidth.cct_bandwidth(..., scaleregul=0)` 算带宽，再传给 `sp.rdrobust(h=..., b=...)`，结果与 Stata 一致。建议把这几个 rdrobust 选项都暴露出来。`stdvars` 尤其需要，见 A1。

1.47.0 实测：两个函数的签名都没有这 5 个参数，逐个传入都报 `TypeError`；私有函数 `cct_bandwidth(..., scaleregul=0)` 仍可用（h = 34.98279）。

### C3. `sp.rdms(..., xnorm=...)` 不返回合并估计 · 严重：低 〔1.47.0：撤销〕

Stata 的 `rdms ..., xnorm(xnorm)` 在三个边界点之外还报告第 4 列，即在垂直距离上做的合并 `rdrobust`。StatsPAI 接受 `xnorm` 参数，却只返回三个点的估计，`normalized` 是 `None`。复现时用 `sp.rdrobust(df, y, x="xnorm")` 补上这一列，结果与 Stata 一致。建议放进 `RDMultiResult.normalized`，与 `sp.rdmc` 一致。

1.47.0 实测（撤销原结论，1.46.6 结果相同）：`rdms(..., xnorm=)` 返回合并估计，只是不放在 `normalized` 里，而在 `pooled_estimate`（0.264285，即 `sp.rdrobust` 在 `xnorm` 上的常规估计）、`pooled_se`（稳健标准误）、`pooled_ci`、`pooled_estimate_robust` 中，`summary()` 打印 "Pooled" 行，`xnorm` 的 docstring 也这样写。原复现只看了 `normalized`。仅剩一个小缺口：合并估计的带宽和有效样本数没有保存（Stata 第 4 列会报告），需要时仍要另跑一次 `sp.rdrobust`。

### C4. `sp.rdrobust` 结果的主估计是偏差校正估计，Stata 报告的是常规估计 · 严重：低 〔1.47.0：仍存在〕

`sp.rdrobust(df, y="Y", x="X")` 的摘要第一行是 "RD Effect: 2.98"，`.estimate` 是 2.983，都是偏差校正估计。Stata 和书中报告的点估计是常规估计 3.0195，偏差校正估计只用来构造稳健置信区间。用户照着 `.estimate` 写论文，会与书和 Stata 对不上。建议：
- 让摘要和 `.estimate` 给出常规点估计配稳健置信区间，与 rdrobust 的输出一致；
- 或者在摘要里同时列出两者并注明。

1.47.0 实测：`.estimate` = 2.983240，`.se` = 1.679893（稳健）；常规估计 3.019526。补充：`summary()` 下方的 Inference 表同时列出了 Conventional 和 Robust 两行（1.46.6 也有），问题在于首行 "RD Effect" 和 `.estimate` 取的是偏差校正值。

### C5. `rdmc` 和 `rdwinselect` 结果中字段含义与 Stata 不同 · 严重：低 〔1.47.0：仍存在〕

- `sp.rdmc(...).cutoff_results[j]` 里，`estimate` 是常规估计，`se` 却是稳健标准误，`p_value` 用的是偏差校正估计。三者放在一起容易被误用，比如拿 estimate/se 算 z 值。Stata 的 `e(b)` 是偏差校正估计，`e(coefs)` 是常规估计。*Extensions* 代码段 32 用 `e(b)`，复现时要改用 `estimate_robust`。建议把 `se` 改名为 `se_robust`，或者配上 `estimate_robust`。
- `sp.rdwinselect` 的 `window_right` 是驱动变量尺度上的窗口端点，Stata 的 `r(results)` 给的是距断点的长度。断点不为 0 时两者不同，比如 *Extensions* §4 的 `cutoff(0.00005)`。Stata 自己也不统一：它的 `r(w_right)` 又是端点。
- `sp.rdrandinf(ci=...)` 只接受网格，不接受 Stata 式的 `(alpha, 网格)`。传错时报的是 NumPy 的 "setting an array element with a sequence"，看不出原因。

1.47.0 实测：三项都没有变化。`cutoff_results[0]` 中 `estimate` = 0.346432（常规）、`se` = `se_robust` = 0.046747、`estimate_robust` = 0.360231、`se_conventional` = 0.040365，`p_value` 对应 `estimate_robust / se_robust`（`estimate_robust` 和 `se_conventional` 两个键已经存在，问题只是 `se` 的命名和配对）。`rdwinselect` 的 `window_right` 是端点（`c=0.000005` 时第一个窗口为 0.010005），docstring 写明了这一点。`ci=(0.05, 网格)` 仍报 `ValueError: setting an array element with a sequence...`。

---

## D. 不是 StatsPAI 的问题（记录在此，供参考）

### D1. Stata 18 的 `permute` 改了双侧 p 值的定义，rdrandinf 在离散统计量上的 p 值因此偏离 rdlocrand 的定义

- **现象**：二值协变量的置换 p 值，Stata 与 StatsPAI 的差距远超蒙特卡洛误差，共 5 例：

  | 协变量 | Stata | StatsPAI | 20 万次置换的 P(\|T\*\| ≥ \|T\|) | 20 万次置换的 2·min(单侧 p) |
  |---|---:|---:|---:|---:|
  | demwinprv1（*Extensions* 表 2） | 0.466 | 0.341 | 0.336 | 0.456 |
  | demwinprv2 | 0.950 | 1.000 | 1.000 | 0.993 |
  | dopen | 0.242 | 0.129 | 0.149 | 0.234 |
  | male（*Extensions* 表 8） | 0.778 | 0.654 | 0.667 | 0.731 |
  | bpl_north_america | 0.442 | 0.376 | 0.405 | 0.466 |

  换种子并用 5,000 次置换重跑 Stata，demwinprv1 仍然是 0.45–0.46，说明这不是随机误差。
- **原因**：
  - rdlocrand（论文和 R、Python 版）把双侧 p 值定义为置换统计量绝对值不小于观测值的比例，即 P(\|T\*\| ≥ \|T\|)。StatsPAI 也是这样算的。
  - Stata 的 rdrandinf 调用 Stata 自带的 `permute` 来算 p 值。Stata 18 的 `permute`（3.2.0，2023 年 1 月）不再返回 `r(p)`，rdrandinf 于是退回到 `r(p_twosided)`。它的定义见 `permute.ado` 的 `SetTwoSided`：`min(1, 2·min(c_lower, c_upper)/n)`。
  - 统计量的置换分布对称时，两种定义差不多。二值变量在 15 对 25 这种不等组下，差均值的分布是离散且偏斜的，两者就差很多。
  - rdrandinf 自己的 Bernoulli 分支又是用 Mata 算 `mean(abs(B) :>= abs(obs))`。同一个命令里两种定义并存。
- **结论**：StatsPAI 是对的，即符合 rdlocrand 的定义。这是 rdlocrand 的 Stata 版在 Stata 18 上的问题，可以反馈给 rdlocrand 作者：rdrandinf 应该从 `permute` 的保存结果里自己算 P(\|T\*\| ≥ \|T\|)。

### D2. rdrobust 11 去掉了 `vce(nncluster)`

*Foundations* 代码段 27–28 用 `vce(nncluster prov_num)`。rdrobust 11 提示 "vce(nncluster) is not supported. Switching to vce(cr1)"，所以数字与书中不同。StatsPAI 的 `cluster=` 也是 CR1，两边一致。

### D3. rdlocrand 自己各语言的方差也不一致

TSLS 的标准误，Stata 和 Python 用 HC0，R 用 HC1，见 A4。rdlocrand 3.0 的 CHANGELOG 明说三种语言"保留各自原有的方差默认值"。

### D4. 作者代码与数据中的陷阱

- **Float 存储**：*Extensions* §5 的 `gen aux1 = abs(running_sisben)` 没写 `double`，存成了 float。垂直距离 `xnorm` 因此带有 float 舍入，Stata 的 h 是 10.81611，官方 Python 2.1.1 在 double 上算出 10.81470。复现时要把这两个辅助变量也存成 float32。
- **int16 溢出**：`running_saber11` 存为 int16，在 NumPy 里平方会溢出，Stata 总是用 double 计算。这是我自己的复现代码先踩到的，现在 `cit_data.read_data()` 统一转成 float64。
- **变量名缩写**：*Extensions* §3 表 4、表 5 的循环里写的是 `X`。数据里没有 `X`，只有 `X1`，靠 Stata 的变量名缩写才能运行。
- **推荐窗口是蒙特卡洛结果**：*Extensions* §3 选定的窗口 0.13000107 来自置换 p 值。这次 Stata 运行推荐的是 0.240，因为没有一个窗口在 15% 水平被拒绝，所以取了最大的窗口。作者代码之后直接用 0.13000107，复现也照此处理。
- **作者注释过时**：作者 do 文件开头说新版 rdrobust 要加 `masspoints(off) stdvars(on)` 才能复现书中数字。在 rdrobust 11 里 `stdvars` 已经默认开启。

### D5. 环境说明

为了用最新版作对照，这次把本机 Stata 的包升级了：rdrobust 10.0.0 → 11.1.1，rddensity 2.3 → 3.0，lpdensity 2.3.1 → 3.0.1；另外新装了 rdlocrand 3.0 和 rdmulti。rdrobust 10.0.0 没有测试过。其他教材里只有 Mixtape 第 6 章（`books/causal-inference-mixtape/stata/ch06.do`）用到 rdrobust/rddensity，它的 Stata 结果是在旧版下生成的；以后重跑 Stata 会改用 11.1.1，可能受 A1、A2 影响。
