# StatsPAI 问题汇总 — Hanck, Arnold, Gerber, Schmelzer《Introduction to Econometrics with R》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：在线书第 2–16 章中所有产生估计值、检验或数字的 R 代码（交互练习除外）。脚本在
  `books/hanck-econometrics-with-r/`。
- 结果：**288 ✅ · 1 ⚠️ · 0 ❌ · 2 🎲**。唯一的 ⚠️（`sec15_5_ml`）是 Stata `arima` 默认收敛标准太松，不是 StatsPAI 的问题（见下文 D）。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下列 B、C 各条都不在其中。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 6 条逐条处理完毕：4 条已修，1 条此前已修，1 条无需改动；“已知、已在其他书记录”和 D 节不重复计数。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_formula.py`、`tests/test_book_dec05_systems.py` 和 `tests/test_book_dec05_ols.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | pandas 可空列（`Int64` / `Float64` / `boolean`）进 patsy 前转成 numpy 类型，`C()` 的水平名不变。结果与普通 int64 / bool 列逐位相同，带缺失时等于先删这些行再拟合 |
| B2 | 已修 | `sp.ivreg` 第一阶段精确拟合（按相对阈值判断）时发 `AssumptionWarning`，第一阶段 F、KP rk Wald F 和有效 F 都报 `inf`，不再是 3.7e33 |
| C1 | 已修 | `sp.regress(robust="hac")` 新增 `hac_kernel=`（含 `"qs"`）、`hac_bandwidth=`（含 Andrews 自动带宽）和 `hac_prewhite=`，计算走 `sp.lrvar`。与 R sandwich `vcovHAC` 一致到 1e-9，FrozenJuice 上 se(FDD) 0.133854508342 |
| C2 | 已修 | `hac_lags="nw1994"` 对应 R `NeweyWest(lag=NULL)`，带宽 0.5854233，与 R 一致。默认路径不变 |
| C3 | 此前已修 | `sp.probit` / `sp.logit` 的 docstring 已写明 `"robust"` 是 Stata `vce(robust)`（HC0 × N/(N−1)），`"hc1"` 乘 N/(N−K)，两者不是同义词 |
| C4 | 无需改动 | 有意的设计：`residuals(as_series=True)` 返回按估计样本索引的 Series，正是报告要的；默认返回数组，避免按索引对齐静默改变现有代码的结果 |
| D | 无需改动 | R 包、书中代码和 Stata 一侧的问题 |

## A. 算错的数值

本书范围内**没有发现** StatsPAI 算错的数值。R 书里三种 HAC 方差（`NeweyWest` 固定滞后、`NeweyWest` 自动滞后、`vcovHAC`）、
ADF / DF-GLS、VAR 迭代预测、GARCH(1,1)、Cochrane–Orcutt、精确 ML 的 AR(1) 误差回归都与 Stata（以及本地 R 4 / sandwich 3.1.3）一致。

## B. 运行报错 / 静默行为

### B1. `C()` 作用于 pandas 可空整数列（`Int64`）时报 patsy 内部错误 · 严重：低

- **最小复现**：
  ```python
  import numpy as np, pandas as pd, statspai as sp
  rng = np.random.default_rng(0)
  d = pd.DataFrame({"x": rng.standard_normal(200), "g": rng.integers(1, 5, 200)})
  d["y"] = d.x + rng.standard_normal(200)
  d["g"] = d.g.astype("Int64")          # 可空整数，带 NA 的整数列读进来常常是这个类型
  sp.regress("y ~ x + C(g)", data=d)
  # MethodIncompatibility: Could not evaluate the formula 'y ~ x + C(g)':
  #   Cannot interpret 'Int64Dtype()' as a data type
  ```
- **Stata 对应**：`regress y x i.g` 正常运行。
- **疑似原因**：patsy 的类别嗅探调用 `np.issubdtype(Int64Dtype(), np.bool_)`，pandas 扩展类型不被 NumPy 识别。
  StatsPAI 已经在公式求值前把整数列转成 float64（CHANGELOG 中 `I(pop**3)` 一条），但没有覆盖 `Int64` 这类扩展类型。
- **本书中的绕法**：第 13 章 STAR 的 `schoolidk` 改用 `astype(float)`。
- **建议**：公式求值前把 `Int64`/`Float64`/`boolean` 扩展列转为 float64（`pd.NA`→`nan`），`C()` 的水平名仍取整数。

### B2. `sp.ivreg` 在第一阶段完全拟合时不提示，第一阶段 F 打印为 3e32 · 严重：低

- **最小复现**（书第 13.4 节模糊断点：书中把处理*概率* 0/0.8 当作处理变量，它恰好等于 0.8×工具变量）：
  ```python
  d["D"] = (d.x > 0).astype(float); d["P"] = 0.8 * d.D
  r = sp.ivreg("y ~ x + (P ~ D)", data=d)
  print(sp.regtable(r))     # First-stage F 304299612352651503910230719201280.00
  ```
- **Stata 对应**：`ivregress 2sls y x (P = D)` 拒绝估计，`r(481)`（"D omitted because of collinearity"）。
- **说明**：系数本身是对的（恰好识别、第一阶段 R²=1 时 2SLS 等于 `y` 对 `P`、`x` 的 OLS，第 13 章已与 Stata `regress Y treatProb W` 比对一致）。
  问题只是显示：浮点下的"无穷大"F 被原样打印，也没有任何提示。
- **建议**：第一阶段残差平方和为 0（相对容差内）时把 F 报为 `inf`，并给一条 `AssumptionWarning`（"内生变量是工具变量的线性组合"）。

## C. 缺功能（本书中用别的写法绕过）

### C1. `sp.regress` 没有 R `sandwich::vcovHAC()` 的默认估计量（QS 核 + Andrews 带宽）· 严重：中

- **现象**：第 15 章 `coeftest(m, vcov. = vcovHAC)` 是 R 里最常用的 HAC 写法，默认是二次谱（QS）核、Andrews (1991) AR(1) 插入带宽
  （截距的得分权重为 0）、不预白化、乘 n/(n−k)。`sp.regress(robust="hac")` 只有 Bartlett 核（Newey–West）。
- **本书中的写法**（与 R 一致到 1e-9，与 Stata Mata 实现 `qshac.ado` 一致）：
  ```python
  sc = X * u[:, None]                         # 得分，截距在前
  bw = sp.lrvar(sc[slopes], kernel="qs", bandwidth="andrews", demean=False).bandwidth
  meat = sp.lrvar(sc, kernel="qs", bandwidth=bw, demean=False).lrvar
  V = n * B @ meat @ B * n / (n - k)          # B = (X'X)^-1
  ```
  例：`FOJC_pctc ~ FDD`，带宽 0.5854233，FDD 的标准误 0.1338545（R 0.1338545083，Stata 一致）。
- **建议**：`sp.regress(robust="hac", hac_kernel="qs", hac_bandwidth="andrews")`，或直接 `robust="vcovhac"`，文档写明与 `sandwich::vcovHAC` 的对应关系
  （`sp.lrvar` 已有全部部件，只差包装）。

### C2. `robust="hac"` 没有 Newey–West (1994) 自动滞后（R `NeweyWest(lag = NULL)`）· 严重：低

- **现象**：第 15、16 章 `NeweyWest(m, prewhite = F, adjust = T)` 不给 `lag`，R 用 `floor(bwNeweyWest(m))`
  （Bartlett、斜率得分之和、引导滞后 `floor(4 (n/100)^(2/9))`）。`sp.regress` 的默认滞后是经验规则，不是这个。
- **本书中的写法**：`sp.lrvar(斜率得分按行求和, kernel="bartlett", bandwidth="newey-west", integer_lag=True, demean=False).bandwidth - 1`
  作为 `hac_lags`。第 15.5 节模拟数据得 8，与 R `bwNeweyWest`=8.0706 一致；第 16.3 节 VECM 两个方程 12 和 4，标准误与 R 一致。
- **建议**：`hac_lags="nw1994"`（或 `"auto"`），按 sandwich 的权重约定（截距权重 0）。

### C3. `sp.probit` / `sp.logit` 的 `robust="hc1"` 与 `robust="robust"` 只差一个因子，容易用错 · 严重：低（文档）

- **现象**：`robust="robust"` 等于 Stata `vce(robust)`（因子 n/(n−1)）；`robust="hc1"` 用 n/(n−k)。
  第 11 章最初用 `"hc1"`，结果全部 ⚠️：k=2 时标准误比 Stata 大 √((n−1)/(n−k))（n=200 时 1.002522 倍），HMDA 的 k=11 模型差约 2e-3。
- **建议**：在 `probit`/`logit` 的 docstring 里写明两者的因子，以及"对应 Stata `vce(robust)` 的是 `robust='robust'`"。

### C4. `residuals()`、`fitted_values()` 返回无索引的 ndarray · 严重：低

- 时间序列和带缺失值的数据里，要把残差放回原 DataFrame 只能自己按 `dropna` 后的顺序对齐（第 15 章构造得分矩阵时就要这样）。
  建议提供返回带原索引 Series 的选项。

### 已知、已在其他书记录（不重复计数）

- `sp.regress` 不报告 Root MSE：见 MHE C3，StatsPAI main 已修（`diagnostics["Root MSE"]`）。本书用 `sqrt(Σu²/df_resid)`。
- `sp.sumstats` 只支持固定分位数：见 Stock–Watson C1，main 已修。本书第 4 章用自写的 R type-7 分位数（`pq7.ado` 对照）。
- `C()` 项排在其他项之前、`sp.ivreg` 把外生变量排在内生变量前：见 MHE C4（不改）。本书的 do-file 按 StatsPAI 的顺序写 varlist，`hkfit.stata_order` 调整 IV 的顺序。

## D. 不是 StatsPAI 的问题

1. **书中 R 标准误与 Stata 定义不同**：
   - `plm` 的 `vcovHC(type = "HC1")` 是 HC0×n/(n−k)，没有 G/(G−1)（第 10 章：书 0.2888，Stata/StatsPAI 0.2919）。
   - `glm` 的 `sandwich` 用期望信息矩阵做面包、乘 n/(n−k)；probit 与 Stata 的观测 Hessian 不同（第 11 章：书 0.537，Stata 0.465）。
   - `fGarch::garchFit` 的标准误来自数值 Hessian（ω：0.00197 对 OIM 的 0.00202）；系数一致到五位。
   - `nlme::gls(correlation = corAR1())` 默认 REML；这里与 Stata 都用精确 ML（`sp.arima` 带外生变量 / `arima ..., ar(1)`）。
2. **书中代码本身的问题**（脚本照书复现，并给出更正版本）：
   - 第 14.8 节伪样本外预测把一阶滞后系数乘了前两期的值（`c(1, s[1,1], s[2,1], ...)`），书中 RMSFE 2.67 是这个版本；更正后 2.47。
   - 第 16.1 节直接两步预测同样把 2012:Q3 的值配给了二阶滞后：书 2.44 / 1.67，更正后 1.68 / 1.89（与迭代预测 1.69 / 1.88 接近）。
   - 第 14.7 节 `diff(L(LogGDP), 2)` 是 y(t−1)−y(t−3)，不是 Δy(t−2)；ADF 统计量不受影响，其余系数不同。
   - 第 14.3 节 AR(1) 的"预测误差"写成预测减实际，AR(2) 又是实际减预测。
   - 第 13.4 节"模糊"断点的处理变量是概率 0.8·D，第一阶段完全拟合，估计量只是跳跃除以 0.8（见 B2）。
3. **Stata 一侧**：
   - `arima` 默认收敛标准下停在略低于最大值处（`sec15_5_ml`，对数似然 −697.6351410 对 −697.6351404）；
     加 `tolerance(1e-12) nrtolerance(1e-12)` 后与 StatsPAI 一致到 1e-8。这是唯一的 ⚠️。
   - `dfgls` 的 `r(results)` 第 2 列是 MAIC 而非统计量，要按列名 `DFGLS` 取；`arch` 默认 OPG 标准误，比对时用 `vce(oim)`。
4. **R 包**：`orcutt` 已从 CRAN 下架（R 4.5 无法安装），Cochrane–Orcutt 只与 Stata `prais, corc` 比对。
5. **AIC 选滞后的约定**：`urca::ur.df(selectlags = "AIC")` 在最大滞后的公共样本上比较并保留该样本；`sp.unitroot(lags="aic")`
   与 Stata 一样在选定后用全部可用观测重估。两者都合理，本书按 `ur.df` 写显式回归。
