# StatsPAI 问题汇总 — Sheppard《Introduction to Python for Econometrics, Statistics and Data Analysis》（第 5 版，2021）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`6bd6a3677`，2026-12-08）。
  E1 用主分支源码（`PYTHONPATH=src`）重跑过，问题仍在。
- 范围：讲义中做统计或计量估计的例子，即第 16 章（pandas 的 §16.6 例子）、第 18 章（`olsnw`）、
  第 19 章（概率与统计函数）、第 21 章（statsmodels）、第 22 章（非线性最小二乘）和第 31 章
  （GJR-GARCH、Fama-MacBeth、GMM）。其余各章讲 Python 本身，不在范围内。脚本在
  [`books/sheppard-python-econometrics/`](../books/sheppard-python-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/sheppard-python-econometrics/parity/PARITY.md)
  （59 例：57 ✅ · 1 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` 来自 `books/sheppard-python-econometrics/pye_data.py`，从讲义网页
  （kevinsheppard.com/files/teaching/python/notes/ 下的 `FTSE_1984_2012.zip`、`FamaFrench.zip`、
  `code_from_notes.zip`）和 statsmodels 仓库（标签 `v0.14.4` 的 `statecrime`、`star98`、`sunspots`）
  下载，缓存在 `~/.cache/sheppard-data`。全部公开，不需要登录。讲义里没有设种子的随机数
  （第 19、22 章）改为 NumPy 固定种子抽样，写成 CSV 供 Stata 读取。
- 用到的 StatsPAI 函数：`sp.sumstats`、`sp.ttest`、`sp.regress`（`robust="hc0"`、`"hac"`、
  `"newey"`）、`sp.pwcorr`、`sp.spearman`、`sp.ktau`、`sp.glm`、`sp.arima`、`sp.nls`、`sp.garch`、
  `sp.gmm`。估计值和标准误在所有比较项上都与 Stata 一致；唯一的 ❌ 是 `sp.arima` 的样本量口径（D1）。

## 处理结果（StatsPAI main，2026-12-08）

本报告 3 条逐条处理完毕：E1 已修，D1、D2 此前已修（已随 1.48.0 发布）；缺少的功能本轮不做。测试在 `tests/test_book_dec08b_gmm.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| E1 | 已修（StatsPAI fec0af85f，未发布） | 原因如报告：Gauss-Newton 在这个小残差、52 个矩的问题上线性收敛，步长停在 1e-10 量级，目标函数已不能再降。现在 Gauss-Newton 下降量低于目标函数的舍入（1e-12 相对）时也判为收敛，迭代路径不变，估计值逐位不变；本例 `converged=True`，J 44.3554 不变。真正未收敛时发 `ConvergenceWarning` |
| D1 | 此前已修 | `ARIMAResult.n_used` 已随 1.48.0 发布 |
| D2 | 此前已修 | `sp.gmm` 保存协方差，`vcov()` / `sp.test` / `sp.nlcom` 可用，已随 1.48.0 发布 |
| 缺少的功能 | 部分已有 | 单样本 `sp.ksmirnov(..., cdf=)` 已随 1.48.0 发布；回归残差的长期方差可用 `sp.lrvar(resid, kernel='bartlett', bandwidth=L)` 计算；分布对象和 gamma 等分布的 ML 拟合本轮不开发 |

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| E1 | `sp.gmm` 两步估计在非线性、过度识别的矩条件下报告 `converged=False`，没有任何警告，而估计值已经在最小值处（同一权重下目标函数 0.04323138，与收紧容差后的 Stata `gmm` 相同）。**主分支仍然如此** | 收敛标志 | 31 |
| D1 | `sp.arima` 带季节差分时 `n` 是全部 309 年，Stata `e(N)` 是差分后的 296 个；对数似然相同。主分支已加 `n_used`，只作记录 | 口径（主分支已处理） | 21 |
| D2 | 1.47.0 的 `sp.gmm` 不保存协方差矩阵，`sp.test` 拒绝对 25 个 α 做联合 Wald 检验（讲义 §31.2 的 J 检验）。**主分支已改正**（`sp.gmm` 保存协方差，`vcov()` 和 `sp.nlcom` 可用），只作记录 | 缺功能（主分支已修） | 31 |

## E1 `sp.gmm` 的收敛标志

§31.3：13 个组合、52 个矩条件、42 个参数，两步 GMM（第一步单位权重，第二步用中心化的矩协方差的逆），
`sandwich_weight="estimation"`，`small=False`。

```python
res = sp.gmm(gmm_moments, theta0, method="twostep", center=True,
             sandwich_weight="estimation", jacobian=gmm_jacobian, param_names=names13, small=False)
res.diagnostics["converged"]   # False，没有 ConvergenceWarning
res.params[-3:]                # λ = 0.8408098, 0.28809815, 0.63500972
res.diagnostics["J_stat"]      # 44.3554（Stata estat overid：44.3554）
```

用数值雅可比（不传 `jacobian=`）结果一样。原因在 `gmm/general_gmm.py` 的
`_gauss_newton_polish`：每一步只在 `f1 <= f0 * (1 + 1e-12)` 时接受，而停止条件要求相对步长小于
1e-14。本例第二步在估计值附近的步长停在约 1.5e-10（相对），目标函数已不能再下降，于是 100 步用完
后返回 `False`。主分支（`6bd6a3677`）的这段代码只把步长计算移到了 `_gn_step`，两个阈值没变；用主分支
源码重跑，仍然是 `converged=False`、无警告。

（对照：Stata `gmm ..., twostep center` 用默认容差时第二步 43 次迭代就停了，目标函数 0.04323186，比最小值高 5e-7；加 `conv_ptol(1e-10) conv_vtol(1e-14)` 后 140 次迭代到达 0.04323138，与 StatsPAI 相同。所以 StatsPAI 的估计其实比 Stata 默认设置更准，只是标志报错。）

问题有两个：（1）估计已经收敛却报告未收敛，用户会误以为结果不可用；（2）真的未收敛时也不发警告，
`converged=False` 只在 `diagnostics` 里，容易被忽略。建议：相对步长阈值放宽到 1e-10 左右，或者在
目标函数不再下降（回溯失败）且梯度 `D'W ḡ` 足够小时判为收敛；判为未收敛时发 `ConvergenceWarning`。
QuantEcon 一书的 E1（γ 识别很弱时 `converged=False`）在主分支已改正，本例是另一条路径。

## D1 `sp.arima` 的样本量

```python
r = sp.arima(sunspots["SUNACTIVITY"].to_numpy(), order=(1, 0, 0), seasonal_order=(0, 1, 0, 13))
r.n                          # 309；model_info["n_diffuse"] = 13
r.log_likelihood             # 与 Stata 一致
```

Stata：`arima S13.SUNACTIVITY, ar(1) noconstant`，`e(N)` = 296。statsmodels `SARIMAX` 的 `nobs` 也是 309，
所以 1.47.0 的口径与讲义一致，与 Stata 不一致。主分支 `[Unreleased]` 新增 `ARIMAResult.n_used`
（差分后的观测数，即 296），`n` 不变。本书保留这个 ❌ 并在 PARITY 中加注。

## D2 `sp.gmm` 之后的联合检验

讲义 §31.2 用 `alpha @ inv(vcvAlpha) @ alpha.T` 检验 25 个定价误差是否同时为零。1.47.0 中
`sp.test(res, ...)` 抛出 `MethodIncompatibility`，因为 `sp.gmm` 的结果只有标准误、没有协方差矩阵。
主分支 `[Unreleased]` 写明 "`sp.gmm` stores its covariance, so `vcov()` and `sp.nlcom` work"，
本书在 1.47.0 下不比较这一项（列入"未覆盖"）。

## 口径说明（不是错误）

- `sp.spearman` 的 p 值来自 t 分布近似，即 Stata 的 `r(p_tdist)`，与 `scipy.stats.spearmanr` 相同；
  Stata 18 打印的 `r(p)` 来自四阶矩拟合的 beta 分布（本例 0.5504 对 0.5563）。主分支 CHANGELOG
  已写明这一点，本书与 `r(p_tdist)` 比较。
- `sp.sumstats(by="Treated")`：分组变量名以 `treat` 开头时，0/1 分组被标为 `Control` / `Treated`
  （主分支保留了这个设计，只对名字不像处理变量的 0/1 变量改为按取值标注）。本书传入
  `by_labels={0: "0", 1: "1"}` 以便按取值取数。
- `sp.regress(robust="hac")` 没有小样本因子（讲义的 `olsnw`，Stata `ivregress 2sls ..., vce(hac nwest L)`），
  `robust="newey"` 有 N/(N − K)（Stata `newey`）。两者都与 Stata 一致。

## 不是 StatsPAI 的问题

- 讲义 §16.6 的 t 统计量写成 `(t.mean() - nt.mean()) / sqrt(t.var()/t.count() - nt.var()/nt.count())`：
  两组均值的方差应当相加，讲义却相减，打印的 t = 2.37，正确的 Welch 统计量是 1.46。本书比较 Welch 检验
  （`ttest, unequal`），并把讲义的数字打印在旁边。
- 讲义第 19、22 章的随机数没有设种子，打印的数字无法复现；本书改用固定种子的 NumPy 抽样。
- Stata 的 `gmm` 对 103 个参数（§31.2）用数值导数计算协方差，要跑十几分钟；§31.3 的默认容差会让 Gauss–Newton 提前停止（见 E1）。这些是 Stata 的问题。
- 仓库的 `tools/compare.py` 会静默跳过名为 `alpha`、`rho`、`sigma` 等辅助参数的项（只报
  "N StatsPAI terms vs M Stata terms"），本书因此把 GJR 的参数改名为 `alpha1`、`gamma1`、`beta1`，
  把相关系数改名为 `corr`。这是比对工具的问题。

## 缺少的功能（暂不开发，仅记录）

- 单样本 Kolmogorov–Smirnov 检验（`scipy.stats.kstest(x, "norm")`，Stata `ksmirnov x = normal(x)`）：
  1.47.0 的 `sp.ksmirnov` 只有两样本形式。主分支 `[Unreleased]` 已新增
  `sp.ksmirnov(..., cdf=, cdf_params=)`。第 19 章 §19.4。
- 分布函数对象（pdf、cdf、ppf、各阶矩，`scipy.stats.gamma(...)`）和单变量分布的极大似然拟合
  （`gamma.fit`，Stata `mlexp`）。第 19 章 §19.2。QuantEcon 一书也记录了后一项。
- 回归之后报告误差的长期方差（讲义 `olsnw` 返回的 `s2`，Bartlett 核）：`sp.regress(robust="hac")`
  只给协方差矩阵。第 18 章 §18.3。
