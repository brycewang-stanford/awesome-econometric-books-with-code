# StatsPAI 问题汇总 — Tsay《Analysis of Financial Time Series》第 3 版（Wiley 2010）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现，对照 Stata 18 MP。
  已查 StatsPAI 主分支（`6bd6a3677`）的 `CHANGELOG.md` `[Unreleased]` 和源码，每条都注明主分支上的状态。
- 范围：第 1、2、3、6、7、8、9、11 章的例子。书的页面只有第 4、5、6、7、8、10 章的 RATS / SCA / R / Fortran 程序，
  都放在 [`original/`](../books/tsay-analysis-financial-time-series/original/)。其余各章按正文移植。
  脚本在 [`books/tsay-analysis-financial-time-series/`](../books/tsay-analysis-financial-time-series/)，
  逐例报告见 [`parity/PARITY.md`](../books/tsay-analysis-financial-time-series/parity/PARITY.md)
  （**86 ✅ · 5 ⚠️ · 4 ❌ · 0 🎲**，共 95 项）。
- 复现数据：`read(...)` 来自 `books/tsay-analysis-financial-time-series/af_data.py`，它从 Tsay 的芝加哥大学主页
  （`https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/`）下载 35 个文本文件到
  `~/.cache/afts-data`。数据全部公开，不需要登录，也没有需要手动下载的文件。

## 处理结果（StatsPAI main，2026-12-08）

本报告各条逐条核对完毕：A1、B1 已随 1.48.0 发布；A2 按既定决定保留；B2 和 C3 用已有的 `fixed=` 即可，不需要改代码；其余缺少的功能本轮不做。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | ω 很小时的 OIM 标准误修正已随 1.48.0 发布 |
| A2 | 不改（既定决定） | 与 Brooks 报告 A1 相同：|z| 项在估计值附近有折点，数值 Hessian 依赖步长，保留现有步长 |
| B1 | 此前已修 | `ARIMAResult.n_used`（= Stata `e(N)`）已随 1.48.0 发布，`n` 不变 |
| B2 | 已有（无需改动） | 已验证：`sp.garch(r, ar=2, fixed={'ar[1]': 0.0})` 把滞后 1 期固定为 0（SE 为 NaN），得到书中只有常数项和滞后 2 期的均值方程 |
| C3 | 已有（无需改动） | 已验证：`sp.garch(..., dist='t', fixed={'nu': 5.0})` 固定自由度为 5，可与 `ar[1]` 一起固定 |
| C1、C2、C4、C6、C7、C9 | 此前已有 | 按报告的主分支状态，均已在 1.48.0 中 |
| C2（CHARMA、RCA）、C5、C6（ADS 分解）、C8、C10、C11 | 未做 | 新功能，本轮不开发，保留记录 |

| 编号 | 问题（一句话） | 类别 | 章节 | 主分支状态 |
|---|---|---|---|---|
| A1 | ω 很小（约 3e-6）时，`sp.garch(vce="oim")` 的 ω、α、β 标准误偏小 14%–36%（估计值和对数似然与 Stata 一致） | 算错的标准误 | 7 | 已修，未发布 |
| A2 | EGARCH 均值项 μ 的标准误与 Stata 差 1%：\|z\| 项在估计值附近让似然出现折点，数值 Hessian 依赖步长 | 数值 Hessian 的精度 | 3 | 已知（Brooks 报告 A1），保留不改 |
| B1 | 有差分时 `sp.arima` 的 `result.n` 是差分前的观测数（84），Stata `e(N)` 是差分后的观测数（79） | 约定差异 | 2 | 已新增 `n_used`，未发布 |
| B2 | `sp.garch(ar=)` 只接受整数阶数，不能只放滞后 2 期（书中 RATS 程序为 `rt - p0 - p2*rt{2}`） | 缺功能 | 7 | 新增 `fixed=`，未验证能否固定 AR 系数 |
| C1–C11 | 本书用到、1.47.0 没有的方法（见 C 节） | 缺功能 | 2–12 | 见 C 节 |

## A. 算错的数值

### A1 `sp.garch` 在 ω 很小时 OIM 标准误偏小（❌ `ex7_3_garch`、`ex7_3_garch_t`）

IBM 日对数收益（1962-07 至 1998-12，9,190 天，`d-ibm6298.txt`），拟合 AR(2)-GARCH(1,1)，分别用正态分布和 t 分布。

```python
import numpy as np, statspai as sp
from af_data import read
r = np.log1p(read("d-ibm6298").rtn.to_numpy())
g = sp.garch(r, ar=2, vce="oim")                 # Stata: arch r, ar(1/2) arch(1) garch(1) $tight
gt = sp.garch(r, ar=2, dist="t", vce="oim")      # Stata: ... distribution(t)
```

| 参数 | StatsPAI 1.47.0 SE | Stata SE | 比值 |
|---|---|---|---|
| 正态 ω | 4.144e-7 | 5.817e-7 | 0.71 |
| 正态 α | 0.005601 | 0.006498 | 0.86 |
| 正态 β | 0.006055 | 0.007865 | 0.77 |
| t ω | 3.274e-7 | 5.142e-7 | 0.64 |
| t α | 0.004819 | 0.005732 | 0.84 |
| t β | 0.005096 | 0.007131 | 0.71 |

均值部分的标准误、全部估计值和对数似然都与 Stata 一致。原因是数值 Hessian 的步长下限（1e-2 × 1e-4）约为 ω 的三分之一。
把收益乘以 100 后，ω 变大，标准误就与 Stata 一致。

主分支 `CHANGELOG.md` `[Unreleased]` 有 "`sp.garch` standard errors when omega is small"。我用主分支 `6bd6a3677` 复跑了正态模型：
ω 的标准误 5.8169e-7（Stata 5.8173e-7），α 0.0064973（Stata 0.0064976），已经一致。**已修，等待发布。**

### A2 EGARCH 均值项的标准误差 1%（⚠️ `sec3_8_egarch`）

IBM 月对数收益 1926–1997（864 个月），AR(1)-EGARCH(1,1)。估计值与 Stata 一致到 2e-5，对数似然都是 1166.03。
μ 的标准误差 1%，因为 \|z\| 项在估计值附近有折点，数值 Hessian 依赖差分步长。
这条与 Brooks 报告 A1 相同，StatsPAI 有意保留现有步长，这里只做记录。

## B. 约定差异与不便

### B1 有差分的 ARIMA 的观测数（❌ `sec2_8_jnj`）

强生季度每股收益取对数，拟合航空模型 ARIMA(0,1,1)×(0,1,1)₄。估计值和标准误一致到 1e-6，但
`result.n` = 84（差分前的观测数），Stata `e(N)` = 79（经过一阶差分和季节差分之后的观测数）。
主分支已新增 `ARIMAResult.n_used`（差分后的观测数，对应 Stata `e(N)`），`n` 不变。**未发布。**

### B2 `sp.garch` 不能用子集 AR 均值方程

例 7.3 的 RATS 程序（`example7-3a.rats`）的均值方程只有常数项和滞后 2 期。`sp.garch(ar=2)` 一定会同时估计滞后 1 期，
所以这里两边都改为拟合完整的 AR(2)。主分支新增了 `fixed=` 参数，但我没有验证它能否把 `ar[1]` 固定为 0。
如果能，就可以复现书中的模型。

## C. 缺少的功能（本书用到，1.47.0 没有）

按本项目的约定，移植只使用已发布的 API。以下内容在书的 README 中列为 "Not covered"。

| 编号 | 功能 | 书中位置 | 主分支状态 |
|---|---|---|---|
| C1 | 子集 ARMA（固定为 0 的系数，如 `ar(1 3)`） | 第 2 章 | 已有：`sp.arima(order=([1, 3], 0, ...))` |
| C2 | IGARCH / RiskMetrics、APARCH、NGARCH；CHARMA、随机系数 AR | 第 3、7 章 | IGARCH / APARCH / NGARCH / TGARCH 已有（`model=`）；CHARMA、RCA 没有 |
| C3 | t 分布 GARCH 固定自由度（例 7.3 中 ν = 5） | 第 7 章（例 7.3） | 新增 `fixed=`，未验证 |
| C4 | ARFIMA（长记忆） | 第 2 章 | 已有 `sp.arfima` |
| C5 | TAR / SETAR / STAR、神经网络 AR、门限检验 | 第 4 章 | 没有（`sp.threshold` 是 Hansen 门限回归，不是时间序列 TAR）；`sp.mswitch` 在 1.47.0 已有，这次没有移植 MSA 例子 |
| C6 | ACD 持续期模型（EACD / WACD / GACD、TAR-WACD）及价格变化的分解模型 | 第 5 章 | ACD 已有 `sp.acd`；价格变化的 ADS 分解模型没有 |
| C7 | 极值理论：GEV、Hill、GPD / 超阈值（POT）及其 VaR | 第 7 章 | 已有 `sp.gev_fit`、`sp.hill`、`sp.gpd_fit` |
| C8 | VARMA / VMA 模型（例 8.6 的 VARMA(2,1)） | 第 8 章 | 没有 |
| C9 | 多元 Ljung–Box 统计量 Q_k(m) 和样本交叉相关矩阵 | 第 8 章 | Q_k(m) 已有 `sp.mq` |
| C10 | 门限协整（S&P 500 期货与现货） | 第 8 章 | 没有 |
| C11 | 多元 GARCH（EWMA、BEKK、DCC、Cholesky 分解的 GARCH，`ibmsp-*.rats`、`hkja-*.rats`） | 第 10 章 | 没有 |

第 12 章（MCMC，包括随机波动率模型）没有移植：StatsPAI 有 `sp.stochvol`，但 Stata 没有对应命令，无法对照。

## D. 不是 StatsPAI 的问题（记录在案）

- **Stata EGARCH 的局部极大值。** Stata `arch, earch(1) egarch(1)` 从默认起点出发，停在对数似然 1131.55 的局部极大值。
  StatsPAI 达到 1166.03。do-file 改用中性起点 `from(b0, copy)`（不是 StatsPAI 的估计值）后，Stata 也到达 1166.03。
- **Stata `pca` 默认丢掉小特征值的成分。** 债券超额收益（`m-bnd.txt`）协方差矩阵的第 5 个特征值是 7.3e-6，
  低于 Stata 默认的 `mineigen(1e-5)`，所以加了 `components(5) mineigen(0)`。
- **Heywood 情形的约定（❌ `sec9_5_factor_bonds`）。** 对债券收益做 2 因子 ML 因子分析，5 年期债券的唯一性方差落在下界上。
  `sp.factor` 和 R `factanal` 一样把下界设为 0.005，并设 `result.heywood = True`（文档已说明）。
  Stata `factor, ml` 不设下界，得到 1e-6，其余 4 个唯一性方差因此差最多 1.4%。这是有文档的约定，不需要修改。
- **Stata EGARCH 的 Ljung–Box 检验。** `predict` 会填充样本外的行，所以 do-file 加了 `if e(sample)`。
