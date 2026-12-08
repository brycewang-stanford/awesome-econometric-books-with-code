# StatsPAI 问题汇总 — Sargent 和 Stachurski《QuantEcon Lectures》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`6bd6a3677`，2026-12-08）。
  全书 38 例在主分支上重跑仍然全部一致。
- 范围：两套讲义中做估计的六讲。入门系列（`lecture-python-intro`，提交 `7646400`）有
  `simple_linear_regression`、`mle_intro`；中级系列（`lecture-python.myst`，提交 `a837f34`）有
  `ols`、`mle`、`hansen_singleton_1982`、`kalman`。其余讲义是经济模型的求解和模拟，不在范围内。
  脚本在 [`books/quantecon-lectures/`](../books/quantecon-lectures/)，逐例报告见
  [`parity/PARITY.md`](../books/quantecon-lectures/parity/PARITY.md)
  （38 例：38 ✅ · 0 ⚠️ · 0 ❌）。
- 复现数据：`read(...)` 来自 `books/quantecon-lectures/qel_data.py`，从 QuantEcon 的数据仓库
  （github.com/QuantEcon/data-lectures，提交 `43f32e0`）下载，缓存在 `~/.cache/qel-data`。
  全部公开，不需要登录。
- 用到的 StatsPAI 函数：`sp.regress`、`sp.ivreg`、`sp.poisson`、`sp.probit`、`sp.gmm`、
  `sp.kalman_filter`、`sp.esttab`。这些函数在本书所有例子上都与 Stata 一致，**没有发现数值错误**。
  下面是口径和接口上的不便，以及缺少的功能。

## 处理结果（StatsPAI main，2026-12-08）

本报告 5 条逐条处理完毕：3 条已修，2 条此前已修（已随 1.48.0 发布）；缺少的功能本轮不做。测试在 `tests/test_book_dec08b_reports.py` 和 `tests/test_book_dec08b_gmm.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| D1 | 已修（StatsPAI fec0af85f，未发布） | 回归类和受限因变量类结果新增 `.log_likelihood` 属性（Stata `e(ll)`），依次读 `diagnostics['Log-Likelihood']`、`diagnostics['log_likelihood']`、`model_info['ll']`；时间序列结果原来就有。`sp.poisson`、`sp.ologit`、`sp.truncreg`、`sp.tobit` 都能用同一个名字取。不是极大似然估计的结果没有这个属性（`hasattr` 为 False） |
| D2 | 已修（StatsPAI fec0af85f，未发布） | 默认值不变（`small=True`）。`sp.ivreg` 的 docstring 现在写明 `small` 经 `**kwargs` 传给 `sp.iv`，并说明与 Stata `ivregress 2sls` 默认对照时要写 `small=False` |
| D3 | 已修（StatsPAI fec0af85f，未发布） | `J_stat` 不变（估计时的权重，= Stata `estat overid`）。新增 `J_stat_reestimated` / `J_p_reestimated`（S 在最终估计处重估）：NLAG=1 时 1.7704，与讲义的约 1.77 一致。更正：报告说 R `gmm::gmm` 的 J 也用重估的 S，实测不是。R 4.5.2、gmm 1.9.1 的 `specTest` 与 `J_stat` 一致到 2e-11（同一初始权重），即 R 和 Stata 都用估计时的权重 |
| E1 | 此前已修 | 已随 1.48.0 发布 |
| E2 | 此前已修 | 已随 1.48.0 发布 |
| 缺少的功能 | 未做 | 离散 Riccati 稳态解、gamma / 对数正态 / Pareto 的 ML 拟合（`sp.fit_distribution` 目前只有 normal / t / 偏 t / GED）、自定义先验的贝叶斯 AR(1)：本轮不开发，保留记录 |

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| D1 | 对数似然存放的位置不统一：`sp.poisson` 在 `model_info["ll"]`，`sp.ologit` 在 `model_info["log_likelihood"]`（主分支两个键都有），`sp.truncreg` 只在 `diagnostics["log_likelihood"]`；结果对象没有统一的 `.log_likelihood` 属性 | 接口不一致 | 2, 4 |
| D2 | `sp.ivreg` 默认 `small=True`（σ̂² 除以 n − k，t 分布），而 Stata `ivregress 2sls` 默认不加 `small`（除以 n）；与 Stata 默认值对照时需要写 `small=False`，但 docstring 的参数表里没有列出 `small` | 口径、文档 | 3 |
| D3 | `sp.gmm` 两步估计的 J 统计量只用最后一轮估计时的权重矩阵（与 Stata `estat overid` 一致）；标准误默认 `sandwich_weight="reestimated"`，用的是在最终估计处重估的 S。讲义（以及 R `gmm::gmm`）的 J 也用重估的 S，StatsPAI 没有选项给出这一版 J | 口径 | 5 |
| E1 | 1.47.0 中 `sp.gmm` 在目标函数很平（第一步单位权重下 γ 识别很弱）时报告 `converged=False`，估计值却已与 Stata 一致到 1e-7，也没有警告。**主分支已改正**（Gauss–Newton 步改为 `_gn_step`，同一例子报告 `converged=True`），只作记录 | 收敛标志（已修） | 5 |
| E2 | 1.47.0 中 `sp.poisson` 的常数项叫 `_cons`，`sp.regress` 叫 `Intercept`；**主分支已统一为 `Intercept`**。按 1.47.0 写 `params["_cons"]` 的脚本在升级后会出错，本书脚本已改为两种名称都能读 | 命名（已改） | 2, 4 |

## D1 对数似然的位置不统一

```python
import statspai as sp
r = sp.poisson("goals ~ 1", data=goals)
r.model_info["ll"]                 # -7202.293…（与 Stata e(ll) 一致）
"log_likelihood" in r.model_info   # False
sp.ologit(...).model_info["log_likelihood"]      # 有
sp.truncreg(...).diagnostics["log_likelihood"]   # 只在 diagnostics 里
```

Stata 的所有极大似然命令都把它放在 `e(ll)`。同一个量分散在三个地方，脚本只能逐个函数地查
（本书第 2、4 章取 `model_info["ll"]`，Baum 一书的 `sp.ologit` 取 `model_info["log_likelihood"]`）。
建议所有似然类估计都提供同一个键或属性。

## D2 `sp.ivreg` 的 `small` 默认值和文档

```python
b = maketable4[maketable4.baseco == 1]
sp.ivreg("logpgp95 ~ (avexpr ~ logem4)", data=b).std_errors["avexpr"]               # 0.15653（n − k）
sp.ivreg("logpgp95 ~ (avexpr ~ logem4)", data=b, small=False).std_errors["avexpr"]  # 0.15406
```

Stata：`ivregress 2sls logpgp95 (avexpr = logem4)` 的标准误是 0.15406；linearmodels 的
`IV2SLS(...).fit(cov_type="unadjusted")` 也是 0.15406。`small=` 由 `**kwargs` 传给 `sp.iv`，
但 `sp.ivreg` 的参数表里没有它，只有读 `sp.iv` 的文档才知道。默认值与 Stata 相反这一点本身
可以保留，但应写进 `sp.ivreg` 的文档。

## D3 两步 GMM 的 J 统计量

Hansen–Singleton（1982）表 I，NLAG = 1（238 个月）：

| | StatsPAI `diagnostics["J_stat"]` | Stata `estat overid` | 讲义（S 在 b̂₂ 处重估） |
|---|--:|--:|--:|
| J | 1.710505 | 1.710504 | 约 1.77 |

两种 J 渐近等价，差别是 1/T 阶。StatsPAI 与 Stata 一致，不算错误；但同一个结果对象中，
标准误默认用重估的 S，J 却用估计时的权重，二者不一致。可以考虑让 J 跟随 `sandwich_weight`，
或另报一个 `J_stat_reestimated`。

## 不是 StatsPAI 的问题

- 讲义 `ols` 的正文说 `avexpr` 的均值是 7.07，但代码 `np.mean(df1_subset['avexpr'])`
  （`baseco == 1` 的子样本）算出来是 6.5156。本书按代码计算预测值（8.0916）。
- `ols` 一讲手工做两阶段最小二乘，第二阶段回归的标准误是错的（讲义第 519 行自己也说明了）。
  两边照样计算这个回归，用来核对；正确的标准误来自 `sp.ivreg`（第 3 章 `sec3_3_iv`）。
- 仓库的 `tools/compare.py` 会静默跳过 StatsPAI 一侧名为 `sigma`、`alpha` 等辅助参数的项
  （只报"1 StatsPAI terms vs 2 Stata terms"），本书因此把这些项改名为 `alpha_hat`、`sigma_hat` 等。
  这是比对工具的问题，不是 StatsPAI 的问题。

## 缺少的功能（暂不开发，仅记录）

- 离散 Riccati 方程求解（QuantEcon `Kalman.stationary_values()`，稳态预测误差方差和稳态增益）：
  `sp.kalman_filter` 没有，本书用长序列滤波的 `predicted_cov` 收敛值代替。第 6 章。
- 单变量分布的极大似然拟合（gamma、对数正态、Pareto 的 ML 估计，类似 `scipy.stats.*.fit`
  或 Stata `mlexp`）。`mle_intro` 和 `fitting_distributions` 两讲。
- 自定义先验的贝叶斯 AR(1)（ρ 服从均匀分布、σ 服从半正态分布，并把初值 y₀ 当作来自平稳分布），
  `ar1_bayes` 一讲（不在本书范围内）。
