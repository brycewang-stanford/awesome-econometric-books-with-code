# StatsPAI 问题汇总 — Hansen《Probability and Statistics for Economists》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：作者 R 代码包（`ProbabilityRCode.zip`）中用到数据或模拟的全部程序：`chapter6.R`、`chapter10.R`，
  以及第 2、4、11、12、17、18 章的图形程序。脚本在 `books/hansen-probability-statistics/`。
- 结果：**58 ✅ · 0 ⚠️ · 0 ❌**。没有 StatsPAI 算错的数字；下面都是缺少的功能或接口问题，
  它们迫使本书脚本在若干处改用 NumPy 手算。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下列各条都不在其中。

按严重程度排序。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 6 条逐条处理完毕：5 条已修，1 条无需改动（已撤销）；C 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_panel.py` 和 `tests/test_book_dec05_stats.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | `sp.gmm` 把带标签的协方差存进结果，`vcov()` 和 `sp.nlcom` 都能用。恰好识别时 nlcom(shape·scale) 的标准误等于 sqrt(mean((y−ȳ)²)/n)，一致到 1e-8 |
| B2 | 无需改动 | 报告已撤销，`sp.kdensity` 早已存在 |
| B3 | 已修 | `sp.ksmirnov` 新增单样本检验，如 `cdf="normal", cdf_params=[1.5, 1]`，D 统计量 .080401483784302 / −.148086539864706 与 Stata 一致。p 值差约 1e-6：Stata 把级数截断在 5 项，我们求和到收敛，docstring 已写明 |
| B4 | 已修 | 新增 `sp.mle`。用户给出逐观测的对数似然，用复步法求导，方差可取 oim、opg、robust、cluster，与 Stata `mlexp` 一致到 1e-6 |
| B5 | 已修 | 新增 `sp.ecdf`，与 R `ecdf` 和 Stata `cumul, equal` 一致；`sp.pwcorr(covariance=True)` 与 Stata `correlate, covariance` 一致；未知的 `output=` 现在报错。新增 `sp.histogram`：`bins="sturges"` 与 R `hist()` 的断点和计数完全一致，`bins="stata"` 与 Stata `histogram` 默认组数的密度一致到 1e-13，整数或边界序列与 numpy 一致 |
| B6 | 已修 | `output="numeric"` 时分组键保留原类型（`1`、`2`），展示用的 `output="dataframe"` 仍是文本。标准差列名沿用 Stata 的 "Std. Dev." |
| C | 无需改动 | 记录备查 |

## A. 与 Stata 不一致的数值

无。

## B. 缺失的功能 / 接口问题

### B1. `sp.gmm` 的结果不保存协方差矩阵，`sp.nlcom` 和 `.vcov()` 都不能用 · 严重：中

- **最小复现**：
  ```python
  import numpy as np, pandas as pd, statspai as sp
  rng = np.random.default_rng(0); d = pd.DataFrame({"y": rng.gamma(2, 3, 300)})
  def g(th, D):
      return np.column_stack([D.y - th[0]*th[1], D.y**2 - th[0]*th[1]**2 - (th[0]*th[1])**2])
  r = sp.gmm(g, np.array([1., 5.]), data=d, method="onestep", se="robust",
             param_names=["shape", "scale"])
  r.std_errors                      # 正常：[0.2025, 0.2656]
  sp.nlcom(r, "_b[shape]*_b[scale]")
  # MethodIncompatibility: ... this result carries only standard errors ...
  r.vcov()
  # MethodIncompatibility: This result stores no covariance matrix consistent with its 2 standard errors
  ```
- **Stata**：
  ```stata
  gmm (y - {shape}*{scale}) (y^2 - {shape}*{scale}^2 - ({shape}*{scale})^2), ///
      onestep winitial(identity) vce(robust)
  nlcom _b[shape:_cons]*_b[scale:_cons]      // 正常给出 delta 法标准误
  ```
- **两边数字**：系数和标准误两边一致（本书 `ex10_5_gmm`、`ex10_7_gmm`、`ex12_4_gmm` 全部 ✅）；只是 StatsPAI 无法继续做 `nlcom`。
- **疑似原因**：`sp.gmm` 内部已经算出了三明治协方差（标准误就是它的对角线），但没有写入 `data_info['var_cov']`。
- **影响**：书第 10.5 节"比率的标准误"是 GMM 加 delta 法的标准例子。本书脚本只好把比率改写成 GMM 的一个参数
  （矩条件 `wage − θ₀θ₁`、`education − θ₁`）来绕开，数值与 Stata 一致，但不是读者会写的方式。
- **建议**：`sp.gmm` 把 `vcov` 存进结果，让 `nlcom`、`lincom`、`test`、`vcov()` 都可用。

### B2. ~~没有核密度估计、带宽选择~~ 撤销：`sp.kdensity` 在 1.47.0 已有，本书已改用 · 严重：撤销

- **需求**：书第 2、4、17 章的每一张密度图都是 R 的 `density()`；第 17.9 节讨论带宽
  `bw.nrd0`、`bw.nrd`、`bw.SJ`；第 17.6 节比较矩形、高斯、Epanechnikov 核。
- **现状（已改用）**：第 2、4、17 章的全部核密度改为 `sp.kdensity(bandwidth=, kernel=, grid=)`，
  `bw.nrd0` 改为 `bw_method="silverman"`（与 R 完全相同），`bw.SJ` 改为 `bw_method="sheather-jones"`。
  `sp.kdensity` 的 `uniform`、`epanechnikov` 核支撑为 (−1, 1)，R 是单位方差，所以带宽乘 √3、√5（与 NumPy 手算相差 < 1e-16）。
  三章全部 ✅；第 17 章新增 1 项（Sheather–Jones 带宽本身）。
- **Sheather–Jones**：`sp.kdensity` 精确求解方程（不分箱），得 2.142230050041952；Stata 没有该选择器，
  do-file 用 Mata 对全部样本对求和、二分求根，得 2.142230050041949（✅）。
  书中 R `bw.SJ(w)` = 2.1429722339 与此相差 3.5e-4：R 把样本对差分箱（`nb = 1000`），并且 `uniroot` 的容差只有
  `tol = 0.1*lower`；`bw.SJ(w, nb = 2e6, tol = 1e-12)` = 2.1422279889，与 StatsPAI 一致到 1e-6。不是 StatsPAI 的问题，
  但 `sp.kdensity` 文档写的“R `bw.SJ`”最好注明“不分箱、精确求根，因此与 R 默认值在第 4 位有效数字上不同”。

### B3. `sp.ksmirnov` 只有两样本检验，没有单样本（对给定分布）检验 · 严重：低

- **需求**：第 18 章（图 18.6、18.7）的经验过程 √n(Fₙ − F)，其上确界就是单样本 Kolmogorov–Smirnov 统计量。
- **StatsPAI**：`sp.ksmirnov(data, y, by)` 必须给 `by=`，只能比较两组。
- **Stata**：`ksmirnov u = u`（均匀）、`ksmirnov z = normal(z)`（正态），返回 `r(D)`、`r(D_1)`、`r(D_2)`。
- **本书做法**：NumPy 计算 D⁺ = max(i/n − F(x₍ᵢ₎))、D⁻ = max(F(x₍ᵢ₎) − (i−1)/n)，与 Stata 完全一致（`ex18_6_ks`、`ex18_7_ks` ✅）。
- **建议**：`sp.ksmirnov(data, y, cdf=callable 或 'normal'/'uniform')`，返回 D、D⁺、D⁻ 和精确/渐近 p 值。

### B4. 没有通用的极大似然估计（类似 Stata `mlexp` / R `optim` + Hessian）· 严重：低

- **需求**：第 12 章用 Newton 法估计 Student t 分布的自由度 r 和尺度 v，并用 Hessian 求标准误。
- **StatsPAI**：没有接受任意对数似然的 `sp.mle` / `sp.mlexp`。本书脚本：MLE 用书中的梯度和 Hessian 手写 Newton 迭代；
  另外把得分函数当作矩条件交给 `sp.gmm`（稳健标准误）。两者与 Stata `mlexp` / `gmm` 一致（`ex12_4_mle`、`ex12_4_gmm` ✅）。
- **建议**：`sp.mle(loglik_fn, theta0, data=, vce='oim'|'opg'|'robust')`，返回与 `sp.gmm` 相同的结果对象（带协方差矩阵，见 B1）。

### B5. 没有经验分布函数、直方图密度、样本协方差的函数；`sp.pwcorr` 只返回文本 · 严重：低

- **需求**：书大量使用 `mean(x <= t)`（ECDF）、`hist(freq=FALSE)`（右闭区间、首个区间两端闭）、`cov()`、`cor()`。
- **StatsPAI**：
  - 没有 ECDF / 直方图密度函数（本书用 NumPy 的 `searchsorted`；R 的 `hist` 是右闭区间 (a, b]，`np.histogram` 是左闭，容易出错）。
  - 没有协方差矩阵函数；`sp.pwcorr(df, vars)` 返回的是**格式化字符串**（带星号），不能取数：
    ```python
    type(sp.pwcorr(d, ["a", "b"]))   # <class 'str'>
    ```
- **Stata**：`correlate a b, covariance`、`correlate a b` 都在 `r(C)` 返回矩阵。
- **建议**：`sp.pwcorr(..., output='numeric')` 返回 DataFrame（相关系数、p 值、N）；增加 `covariance=True`；可选 `sp.ecdf`。

### B6. `sp.sumstats(by=)` 的列是 (组标签字符串, 统计量) 的 MultiIndex · 严重：低

- **复现**：
  ```python
  d = pd.DataFrame({"a": np.arange(10.), "g": [1, 2]*5})
  sp.sumstats(d, vars=["a"], by="g", output="numeric", stats=["variance"]).columns.tolist()
  # [('1', 'Variance'), ('2', 'Variance')]
  ```
- **问题**：数值分组变量的标签变成字符串（`'8.0'`、`'9.0'`…），按组取数时必须 `str(float(k))`；排序依赖字符串还是数值未写明。
  另外不加 `by=` 时标准差的列名是 `'Std. Dev.'`，`stats=` 里写的是 `'sd'`，两者不一致，初次使用容易 `KeyError`。
- **建议**：保持分组键的原始类型；或提供 `output='long'`（行 = 变量×组，列 = 统计量）。

## C. 不是 StatsPAI 的问题

- **R 的 `density()` 用分箱 + FFT 在 512 个格点上近似核和**，本书脚本与 Stata 都在选定点上算精确核和，所以数值与书中曲线略有差别（不影响比较）。
- **R 的 `bw.SJ` 在 Stata 中没有**：do-file 用 Mata 精确求解同一方程（见 B2）。
- **随机数**：书用 R 的 `set.seed(429)`；本书改为 NumPy 抽一次写入 CSV，Stata 读同一份数据，所以第 18 章的数字两边完全一致，但与书中图形不是同一组样本。
- **Stata `mlexp` 从已收敛的 Newton 解出发会因 "backed up" 报 r(430)**：do-file 改为从网格搜索的起点出发，正常收敛，结果相同。
- **样本方差的除数**：书中标准误公式用 n−1（`var()`），GMM 的稳健协方差用 n；两边分别对应，不是差异。
