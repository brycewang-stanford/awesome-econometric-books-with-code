# StatsPAI 问题汇总 —— Hyndman 等《Forecasting: Principles and Practice, the Pythonic Way》

书籍目录：[`books/hyndman-fpp-pythonic`](../books/hyndman-fpp-pythonic/)
对照：Stata 18（`arima`、`regress`、`var`/`fcast`、`corrgram`/`wntestq`、`kpss`，以及自写的 Mata 代码：基准预测公式、Guerrero λ、ETS 似然）。
StatsPAI 版本：1.47.0（已查 `CHANGELOG.md` 的 [Unreleased]，没有相关修复）。

几乎所有可比数字都与 Stata 一致：基准预测与区间、准确度指标、交叉验证、回归、ARIMA/SARIMA、带 ARIMA 误差的回归、VAR，以及 ETS（与 Mata 极大似然对照）。
确认的 StatsPAI 问题只有一个，而且很轻微。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 1 条处理完毕：无需改动，只补了文档；第二节记为无需改动。改动在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_arima.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 无需改动 | 不是错误，与漂移项无关（不带漂移时同样偏大）。`forecast()` 给的是精确的有限样本 Kalman 均方误差：季节 MA 约 −0.9、n = 80 时一步均方误差还没收敛到 σ²，恰好多出约 0.14%。R `predict.Arima` 同样高于 σ（105.707347 对 105.684156），我们是 105.707607。`ARIMAResult.forecast` 的 Notes 已写明 |
| 二、不是 StatsPAI 的问题 | 无需改动 | Stata 的局部极大值、不可逆解与约定差异，记录备查 |

## 一、StatsPAI 的问题（按严重程度排序）

### 1. 【轻微】带漂移项且季节差分的 ARIMA：预测标准误比 ψ 权重公式略大（约 0.1%）

- **例子**：第 9.10 节，水泥产量 1988Q1–2007Q4，ARIMA(1,0,1)(2,1,1)₄ 带漂移项（`sec9_10_cement_fc`，⚠️）。
- **最小复现**：

  ```python
  import statspai as sp
  r = sp.arima(y, order=(1, 0, 1), seasonal_order=(2, 1, 1, 4), trend="c")
  fc = r.forecast(10)
  se = (fc["upper"] - fc["forecast"]) / 1.959964
  # se[0] = 102.868，但 sqrt(r.params["sigma2"]) = 102.720
  ```

- **Stata**：

  ```stata
  arima y, arima(1,0,1) sarima(2,1,1,4) technique(nr) vce(opg)
  predict f, y dynamic(77)
  ```

  预测标准误取 σ·(Σ_{j<h} ψ_j²)^{1/2}（`stata/parfc.ado`）。
- **对比**：
  - 参数估计、σ、点预测与 Stata 完全一致（相对差 < 1e-6）。
  - 预测标准误在 h = 1 时为 102.868 对 102.720，h = 10 时为 184.850 对 184.603，相差 0.08%–0.14%。
  - 已知参数下，一步预测的标准误应恰好等于 σ。
- **只出现在这一组合**：
  - 无常数项的季节差分模型（`sec9_9_h02_fc`、`sec9_9_leisure_fc`）一致；
  - d = 1 带漂移项（`sec10_4_air_stoch_fc`、CAF 出口）一致；
  - d = 0 带均值（埃及出口）一致。
- **可能原因**：
  - 在季节差分（D = 1）模型里，漂移项是作为水平上的时间趋势回归系数进入状态空间的；预测方差中可能多算了这一系数的不确定性；
  - 或者季节差分状态的扩散初始化在样本末尾没有完全消失。
- 建议核对 `forecast()` 中有 `trend="c"` 且 D ≥ 1 时的方差计算。

## 二、不是 StatsPAI 的问题（记录备查）

- **H02 的 ARIMA(3,0,3)(0,1,1)₁₂（`sec9_9_h02_aicc`）：Stata 停在局部极大值。**
  - Stata 从两个起点（BHHH 后接 NR、直接 NR）只能到 log L = 252.198；
  - 把 StatsPAI 的估计值代入 Stata 自己的似然（`from(b) iterate(0)`），得到 252.954，更高，所以 StatsPAI 的结果才是极大值。
  - 其余八个候选模型的 AICc 完全一致。
- **H02 去掉最后 24 个月后的测试集 RMSE（`sec9_9_h02_rmse`）**：
  - ARIMA(3,0,3)(0,1,1)、(2,1,3)(0,1,1)、(2,1,4)(0,1,1) 三个模型在训练集上，Stata 同样停在局部极大值（如 214011：Stata 234.18，StatsPAI 237.78）；
  - 其余十三个一致。
- **咖啡馆营业额 K = 3 的傅里叶项回归 + ARIMA(2,1,4) 误差（`sec10_5_cafe_k3`）**：
  - Stata 的 log L 为 408.44，StatsPAI 为 412.36；Stata 停在局部极大值，一个 MA 系数的标准误为 0（Hessian 奇异）。
  - K = 1, 2, 4, 5, 6 都一致。
- **Stata 的 `arima` 有时收敛到不可逆的"孪生解"（似然相同，MA 根在单位圆内，σ 更小）**：
  - 休闲就业 ARIMA(2,1,0)(1,1,1)₁₂ 的季节 MA，θ = −1.33 = 1/(−0.75)；
  - 维多利亚电力需求的 MA(2)。
  - 在 do 文件里把单位圆内的根翻到圆外（z → 1/z，σ → σ/|z|）后重新精修，结果与 StatsPAI 一致。StatsPAI 本身一直给出可逆解。
- **约定差异，不是错误**：
  - Stata 的 `arima` 在季节差分模型里的常数项，是季节差分序列 D4.y 的均值，等于 4 × StatsPAI 的每季度漂移；脚本已换算。
  - ETS 的对数似然采用 forecast/statsforecast 的约定（−½·n·log SSE，乘法误差再减 Σlog|μ|），不含 2π 常数；Mata 版按同一约定导出。
- **接口小差异（可改进，不影响数值）**：
  - `sp.regress(...).residuals` 是方法，而 `sp.arima(...).residuals` 是数组；
  - `sp.arima(trend="t")` 不被接受（漂移只能通过 `trend="c"` 加差分得到）；
  - `sp.fourier_terms(n, m, K)` 在 K = m/2 时自动去掉恒为 0 的 `sin` 项。

  这些都符合文档，但与 statsmodels/statsforecast 的习惯不同，迁移时要注意。
