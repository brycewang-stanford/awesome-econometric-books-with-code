# StatsPAI 问题汇总 — Cameron《Analysis of Economics Data: An Introduction to Econometrics》（2022）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`99e7c11bf`，2026-12-08）：
  B1（`sp.panel` 的时间变量同时作回归元）、B2（`sp.xtsum` 的变量里含面板 id）、C2（`kernel="epan"`）
  已在主分支上修好或加上，未发布；其余各条在主分支上仍是原样。
- 范围：作者网站的 do-file `aed_ch01.do`–`aed_ch17.do`（第 13 章没有 do-file，按书网站链接的
  metricsAI Python notebook 另写了 `stata/ch13.do`），第 1–17 章全部正文例子。脚本在
  [`books/cameron-analysis-economics-data/`](../books/cameron-analysis-economics-data/)，
  逐例报告见 [`parity/PARITY.md`](../books/cameron-analysis-economics-data/parity/PARITY.md)
  （**358 ✅ · 1 ⚠️ · 0 ❌ · 2 🎲**，共 361 项）。
- 复现数据：`read(...)` 来自 `books/cameron-analysis-economics-data/aed_data.py`（作者网站的
  `AED_*.DTA`，缓存在 `~/.cache/aed-data`），Stata 读同一批 `.dta`；随机抽样在 Python 中用固定种子
  生成后写成 CSV，Stata 读同一份 CSV。

本书 361 个结果中 358 个与 Stata 一致到 1e-4 以内（大多数到 1e-10），1 个 ⚠️ 是数值上为零的常数项
（见“不是 StatsPAI 的问题”第 6 条），2 个 🎲 是 MCMC 后验均值，在 Monte Carlo 误差以内。
**没有发现算错的数值。** 下面各条是会报错的调用、默认值与 Stata 不同、缺功能或报错信息误导的地方。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.panel(time="season")` 而 `season` 同时是回归元时报 `ValueError: The column label 'season' is not unique`；Stata `xtset teamid season` 后 `xtreg lnrevenue wins season ...` 正常 | 报错（主分支已修） | 17 |
| B2 | `sp.xtsum(d, ["wins", "teamid"], id="teamid")` 报 `TypeError: factorize requires a Series ...`；Stata `xtsum teamid` 正常 | 报错（主分支已修） | 17 |
| B3 | `sp.panel(robust="cluster")` 默认按 linearmodels 的小样本调整，聚类标准误比 Stata `xtreg, vce(cluster)` 小约 1.7%（FE：0.000681 vs 0.000693）；要加 `ssc="stata"` | 默认值与 Stata 不同（文档已说明） | 17 |
| C1 | 没有 LOWESS 平滑（Stata `lowess`，R `lowess`/`loess`） | 缺功能 | 5 |
| C2 | `sp.kdensity` / `sp.lpoly` 没有 Stata 默认的 Epanechnikov 核（支撑 ±√5）：`"epanechnikov"` 是 Stata 的 `epan2`，要把带宽乘 √5 | 缺功能（主分支已加 `kernel="epan"`） | 2、5 |
| D1 | `sp.lincom(m, f"education + {x!r}*agebyeduc")` 中 `x` 是 `np.float64` 时，表达式含 `np.float64(30.0)`，报“multiplies coefficients together”，误导 | 报错信息误导 | 15 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 6 条逐条处理完毕：1 条已修，5 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_infer_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 此前已修 | 主分支 `sp.panel(time="season")` 在 `season` 同时作回归元时可以估计，wins 0.0024285 |
| B2 | 此前已修 | 主分支 `sp.xtsum` 的变量里含 id 时正常返回 overall / between / within 表 |
| B3 | 此前已修 | 默认仍按 linearmodels 的小样本调整（有意为之），主分支的 `summary()` 已按报告建议注明 `ssc="stata"` 给出 `xtreg` 的 G/(G−1) |
| C1 | 此前已修 | 主分支有 `sp.lowess(data, y, x, bwidth=, mean=, noweight=)` |
| C2 | 此前已修 | 主分支 `sp.kdensity(kernel="epan", bw_method="stata")` 即 Stata 默认的 Epanechnikov 核 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.lincom` 的表达式里出现 `np.float64(30.0)`、`numpy.int64(…)` 这类 numpy 标量写法时按数字读取，不再报“multiplies coefficients together”。有恒等式测试 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 报错 / 默认值与 Stata 不同

1. **B1 `sp.panel` 的时间变量同时作回归元。** 第 17 章 NBA 球队收入（`AED_NBA.DTA`），book 的模型把
   赛季 `season` 同时作为时间索引和线性趋势：
   ```python
   import statspai as sp
   from aed_data import read
   nba = read("nba")
   X = "wins + season + playoff + champ + allstars + lncitypop"
   sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="season", method="re")
   # ValueError: The column label 'season' is not unique.
   ```
   Stata：`xtset teamid season`，`xtreg lnrevenue wins season playoff champ allstars lncitypop, re`
   正常。复现中复制一列 `nba["t"] = nba["season"]` 作时间索引，结果与 Stata 一致到 1e-9。
   主分支（`5adda191d`）已修，用同一调用得到 `wins` 系数 0.0024285。

2. **B2 `sp.xtsum` 的变量里含面板 id。** 同一数据，作者的 do-file 有 `xtsum teamid season wins ...`：
   ```python
   sp.xtsum(nba, ["wins", "teamid"], id="teamid")
   # TypeError: factorize requires a Series, Index, ExtensionArray, np.ndarray or
   #            NumpyExtensionArray got DataFrame.
   ```
   Stata 给出 `teamid` 的 overall / between / within（within sd 为 0）。复现中复制一列 `teamid_copy`
   再汇总，与 Stata 一致。主分支 `[Unreleased]`（“calls that raised now work”）已修。

3. **B3 `sp.panel` 聚类标准误的默认调整。** 同一模型，按 `teamid` 聚类（29 个球队）：
   ```python
   nba["t"] = nba["season"]
   sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="t", method="fe",
            robust="cluster", cluster="teamid").std_errors["wins"]               # 0.000681006
   sp.panel(..., method="fe", robust="cluster", cluster="teamid", ssc="stata")    # 0.000693087
   ```
   Stata `xtreg ..., fe vce(cluster teamid)`：0.000693087；RE 同理（默认 0.000768 vs Stata 0.000780，
   `ssc="stata"` 后一致）。差别来自 linearmodels 的调整因子与 Stata 的 G/(G − 1)·(N − 1)/(N − K)
   不同。文档和 `[Unreleased]` 已说明“不给 `ssc=` 时保持 linearmodels 的调整”。建议：在
   `robust="cluster"` 而未给 `ssc=` 时，于 `summary()` 中写明所用的调整；`sp.regress` 的聚类默认已与
   Stata 一致，`sp.panel` 不同，从 Stata 迁移的用户容易忽略。

## C. 缺功能

1. **C1 LOWESS。** 第 5 章 `lowess price size`（Figure 5.7）。StatsPAI 1.47.0 和主分支都没有 LOWESS
   （`[n for n in dir(sp) if "lowess" in n.lower() or "loess" in n.lower()]` 为空）；`sp.lpoly` 是核加权
   局部多项式，不是 Cleveland 的三次权重 + 稳健迭代。本书复现中这一例没有覆盖（只覆盖了
   `lpoly price size, degree(1) bw(300)`）。建议增加 `sp.lowess(data, y, x, bwidth=0.8, mean=False,
   noweight=False)`，对应 Stata `lowess` 的 `bwidth()`、`mean`、`noweight`。

2. **C2 Stata 默认核。** 第 2 章 Figure 2.5：`kdensity earnings` 默认 Epanechnikov
   K(u) = 3/(4√5)(1 − u²/5)，|u| < √5；第 5 章 `lpoly price size, degree(1) bw(300)` 也用这个核。
   `sp.kdensity(..., kernel="epanechnikov", bw_method="stata")` 的带宽与 Stata `r(bwidth)` 一致，但核是
   `epan2`（支撑 ±1）。复现中用 `bandwidth=√5·h`（`sp.lpoly` 同样用 `√5·300`）得到 Stata 的数（50 个
   格点一致到 1e-12）。主分支已加 `kernel="epan"`（`sp.kdensity` 和 `sp.lpoly`）。

## D. 报错信息误导

1. **D1 `sp.lincom` 与 numpy 标量。** 第 15 章 `lincom _b[education] + meanage*_b[agebyeduc]`：
   ```python
   d = read("earnings"); d["agebyeduc"] = d["age"] * d["education"]
   m = sp.regress("earnings ~ age + education + agebyeduc", data=d, robust="hc1")
   ma = d["age"].mean()                      # np.float64(30.0)
   sp.lincom(m, f"education + {ma!r}*agebyeduc")
   # MethodIncompatibility: 'np.float64(30.0)*agebyeduc' ... multiplies coefficients together;
   #   test and lincom take linear combinations only ...
   ```
   numpy 2 的 `repr` 写成 `np.float64(30.0)`，表达式解析把它当成名字 `np`、`float64` 的乘积。用户写的
   是线性组合，提示却说是非线性。`float(ma)` 后正常，与 Stata 一致。建议：解析时识别
   `np.float64(...)` / `numpy.float64(...)` 字面量，或在报错中指出未知名字 `np`（不是模型中的项）。

## 不是 StatsPAI 的问题

1. **作者 `aed_ch05.do` 第 115 行 `generate double resid = y - yhat`。** 数据里没有 `y`（因变量是
   `price`），这行在 Stata 中报错。参照 do-file 改为 `price - yhat`。另：OLS 残差均值在数值上为零
   （1e-11 量级），比较均值没有意义，改为比较残差的标准差、最小值、最大值。
2. **作者 `aed_ch07.do` 第 87 行 `ttest size = 90`。** 注释说是对 `regress price size` 的斜率做单侧
   检验，但 `ttest size = 90` 检验的是 `size` 的均值等于 90。参照 do-file 保留原命令（与 StatsPAI 的
   `sp.ttest` 一致）；斜率等于 90 的检验在 7.5 节用 `test size = 90` 复现。
3. **作者 `aed_ch17.do` 第 231 行 `regress gs1 l.gs1 l2.gs10`。** 前后文都是 AR(2)（`l.x l2.x`），这里
   第二个滞后写成 `gs10`，大概是 `l2.gs1` 的笔误。参照 do-file 按原文复现（两边一致）。
4. **第 13 章 metricsAI notebook 的联合检验。** notebook 在聚类标准误下用 F(5, n − k) 算 p 值；Stata
   `test` 与 StatsPAI 都用 F(5, G − 1)。复现中以 Stata 为准，notebook 里的这一 p 值因此与两者略有不同。
5. **工具链：仓库 `tools/compare.py` 会跳过名为 `rho` 的项。** 相关系数、`xtreg` 的 `rho` 起初没有被
   比较；复现中改名为 `corr`、`frac_u`。
6. **⚠️ `sec16_8_av`（第 16 章 added-variable 回归）。** 残差对残差回归的常数项理论上为零，StatsPAI
   得 2.1e-16、Stata 得 −5.7e-17，相对差的分母是零，所以记为 ⚠️；斜率和两个标准误一致到 1e-15。
7. **`np.log` 作用在 int8 列上得到 float16。** 第 9 章 `education` 在 `.dta` 中是 byte，
   `np.log(d["education"])` 返回 float16，系数只一致到 1e-3；先 `.astype(float)` 后一致到 1e-12。
   这是 numpy 的类型提升规则。
8. **第 13 章 notebook 的 IV 稳健标准误。** notebook 用 pyfixest 的 HC1，乘 n/(n − k)；Stata
   `ivregress 2sls` 只在加 `small` 时这样做。参照 do-file 用 `vce(robust) small`，与
   `sp.ivreg(robust="hc1")` 一致。
