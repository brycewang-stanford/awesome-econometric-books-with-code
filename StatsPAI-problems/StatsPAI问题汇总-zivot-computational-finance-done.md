# StatsPAI 问题汇总 — Zivot《Introduction to Computational Finance and Financial Econometrics with R》（在线草稿）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  下列各条在 `[Unreleased]` 中都没有出现；主分支 `postestimation/nlcom.py` 的函数表仍没有
  `invnormal`（C4），`inference/bootstrap.py` 仍不能传入重抽样下标（D1），也没有投资组合或
  风险预算函数（C1、C2）。
- 范围：草稿第 1、2、5、7、8、9、12、14、16 章的 R 代码（`original/chNN-*.R`）。脚本在
  [`books/zivot-computational-finance/`](../books/zivot-computational-finance/)，逐例报告见
  [`parity/PARITY.md`](../books/zivot-computational-finance/parity/PARITY.md)
  （96 例：96 ✅ · 0 ⚠️ · 0 ❌）。
- 复现数据：`read(...)` 来自 `books/zivot-computational-finance/zcf_data.py`，从作者的 IntroCompFinR
  仓库（github.com/ezivot/introcompfinr，提交 `b5bf610`）下载 `.rda` 文件，缓存在 `~/.cache/zcf-data`。
  月度价格取每月最后一个交易日（R `to.monthly`）。
- 本书大部分是对收益率的算术。StatsPAI 用到的函数：`sp.sumstats`、`sp.corrgram`、`sp.xcorr`、
  `sp.pwcorr`、`sp.rolling`、`sp.ttest`、`sp.nlcom`、`sp.jackknife`、`sp.bootstrap`、`sp.estat`、
  `sp.regress`。这些函数在本书的所有例子上都与 Stata 一致，**没有发现数值错误**；下面都是缺功能和不便。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | 没有投资组合函数：全局最小方差组合、给定目标收益的有效组合、切点组合、有效前沿（IntroCompFinR `globalMin.portfolio`、`efficient.portfolio`、`tangency.portfolio`、`efficient.frontier`），也没有禁止卖空的二次规划版本 | 缺功能 | 12, 13 |
| C2 | 没有风险预算：组合波动率和 VaR 的边际、成分、百分比贡献（MCR / CR / PCR），以及资产对组合的 β 和相关系数 | 缺功能 | 14 |
| C3 | 不能把一个估计向量和它的协方差矩阵直接"post"成结果对象，供 `sp.nlcom` 做 delta 方法（Stata `ereturn post b V`；R `car::deltaMethod(theta, g, V)`）。只能手工构造 `EconometricResults(..., data_info={"var_cov": V})`，依赖内部字段 | 缺功能 | 8 |
| C4 | `sp.nlcom` 的表达式没有分位数函数 `invnormal()`（Stata `nlcom` 有），也没有 `invt()`；书中 VaR 的 delta 方法只能把 q.05 写成数字常量 | 缺功能 | 8 |
| D1 | `sp.bootstrap` 不能传入重抽样下标，也不返回所用下标。本书与 Stata 的 bootstrap 对照只能靠复现它的抽样顺序（`RandomState(seed).choice(n, n)`，每次重复一次），这是实现细节 | 不便 | 8, 9 |
| D2 | `sp.bootstrap` 的标量结果 `BootstrapResult` 没有 `bias` 属性（R `boot` 打印的 bias）；`JackknifeResult` 有 `.bias`，向量 bootstrap 的 bias 在 `model_info["bias"]` 中，三处不一致 | 不便 | 8, 9 |
| D3 | 对一般序列没有 Jarque–Bera 检验；要先 `sp.regress("x ~ 1")` 再 `sp.estat(fit, "normality")`。`sp.sktest` 是 D'Agostino 检验，不是 JB | 不便 | 9 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：4 条已修，1 条此前已修，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_infer_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 未做 | 新功能（投资组合函数），留待后续一轮 |
| C2 | 未做 | 新功能（风险预算），留待后续一轮 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nlcom((b, V), expr)` 直接接受估计向量（Series / dict）和协方差矩阵（DataFrame / 数组），并检查名称、形状、有限性、对称性和半正定。与 Stata `ereturn post` + `nlcom` 一致 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nlcom` 的表达式新增 `invnormal(p)`、`invt(df,p)`、`invchi2(df,p)`（df 不能依赖参数）。与 Stata 一致：invnormal 的估计 −0.15660124559671（SE 0.01178925075058），invt(10,.05) −0.17349608117942（SE 0.01249408442328） |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.bootstrap(indices=, return_indices=)` 可传入或返回 (B, n) 的 0 起行号矩阵，`BootstrapResult.indices` 保存所用下标。不加 `indices` 时同一种子的抽样与原来完全相同 |
| D2 | 已修（StatsPAI 495cad4e2，未发布） | `BootstrapResult` 新增 `bias`（mean(t*) − t0），`summary()` 也显示。传入 R `boot`（set.seed(7)，R=12）的行号时 bias 0.30625、SE 0.552666572997762，与 R 完全一致 |
| D3 | 此前已修 | 主分支 `sp.jarque_bera(df, "x")` 可直接对序列做检验 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## C. 缺功能

1. **C1 投资组合函数。** 第 12 章（及第 13 章）用 IntroCompFinR：
   ```r
   gmin.port = globalMin.portfolio(mu.vec, sigma.mat)
   e.port.msft = efficient.portfolio(mu.vec, sigma.mat, mu.vec[1])
   tan.port = tangency.portfolio(mu.vec, sigma.mat, r.f)
   ef = efficient.frontier(mu.vec, sigma.mat, alpha.min=-0.5, alpha.max=2, nport=20)
   # 第 13 章：shorts=FALSE，用 quadprog::solve.QP
   ```
   StatsPAI 1.47.0 和主分支都没有对应函数。本书脚本用 NumPy 写闭式解
   （`ch12_portfolio_matrix_algebra.py` 中的 `gmin`、`efficient`、`tangency`、`frontier`），Stata 一侧用 Mata，
   结果一致。禁止卖空的版本（第 13 章）需要二次规划，没有移植。
   - 建议：`sp.portfolio_gmv(mu, cov)`、`sp.portfolio_efficient(mu, cov, target)`、
     `sp.portfolio_tangency(mu, cov, rf)`、`sp.efficient_frontier(mu, cov, ...)`，返回权重、期望收益和标准差；
     `shorts=False` 时用二次规划。

2. **C2 风险预算。** 第 14 章：
   ```r
   MCR.vol.x = (sigma.mat %*% x)/sig.px; CR.vol.x = x*MCR.vol.x; PCR.vol.x = CR.vol.x/sig.px
   MCR.VaR.x = abs(W0*(mu.vec + MCR.vol.x*qnorm(alpha)))
   beta.x = MCR.vol.x/sig.px; rho.x = MCR.vol.x/sig.vec
   ```
   没有对应函数（R 中 PerformanceAnalytics 有 `StdDev(..., portfolio_method="component")`、
   `VaR(..., portfolio_method="component")`）。本书用 NumPy 计算，与 Mata 一致。

3. **C3 由 (b, V) 构造结果对象。** 第 8 章的 delta 方法：
   ```r
   thetahatS = c(mu = muhatS, sigma = sigmahatS)
   var.thetahatS = diag(c(se.muhatS^2, se.sigmahatS^2))
   deltaMethod(thetahatS, "mu+sigma*q.05", var.thetahatS)
   ```
   StatsPAI 中能用的写法：
   ```python
   import numpy as np, pandas as pd, statspai as sp
   b = pd.Series({"mu": 0.0092, "sigma": 0.1008})
   V = pd.DataFrame(np.diag([0.1008**2/172, 0.1008**2/344]), index=b.index, columns=b.index)
   fit = sp.EconometricResults(params=b, std_errors=np.sqrt(pd.Series(np.diag(V), index=b.index)),
                               model_info={}, data_info={"var_cov": V})
   sp.nlcom(fit, "mu+sigma*(-1.6448536269514722)")   # 与 Stata nlcom 一致
   ```
   `data_info["var_cov"]` 是内部字段，没有文档。Stata 对应：
   ```stata
   matrix b = (.0092, .1008)
   matrix colnames b = mu sigma
   matrix V = (.1008^2/172, 0 \ 0, .1008^2/344)
   matrix colnames V = mu sigma
   matrix rownames V = mu sigma
   ereturn post b V
   nlcom _b[mu] + _b[sigma]*invnormal(.05)
   ```
   - 建议：`sp.post(b, V)`（或 `sp.nlcom(b=..., V=..., expression=...)`），直接接受估计和协方差矩阵。

4. **C4 `sp.nlcom` 没有 `invnormal()`。** 1.47.0 和主分支的函数表只有
   `abs, exp, invlogit, ln, log, normal, normalden, sqrt`：
   ```python
   sp.nlcom(fit, "mu+sigma*invnormal(0.05)")   # 报错：未知函数 invnormal
   ```
   Stata 的 `nlcom` 接受 `invnormal(.05)`（常数参数，导数为 0）。本书只好写成数字常量。
   - 建议：加入 `invnormal`（以及 `invt`、`invchi2` 等，参数为常数时导数为 0；参数含系数时用
     `1/normalden(invnormal(p))`）。

## D. 不便

1. **D1 `sp.bootstrap` 的重抽样下标。** 书中 R 用 `set.seed(123)` 和 `boot()`，Python 无法复现 R 的随机数。
   为了让 Stata 用同一组重抽样，本书 `zcf_data.boot_indices()` 按 `sp.bootstrap` 的抽法重新生成下标：
   ```python
   rng = np.random.RandomState(seed)
   idx = np.vstack([rng.choice(n, size=n, replace=True) for _ in range(reps)])
   ```
   再写到 `<cache>/csv/boot_msft172.csv`、`boot_five203.csv` 给 Stata。结果与 `sp.bootstrap(..., seed=123)`
   完全一致（`ex8_6_*`、`ex9_11_boot`、`ex9_11_varboot` 全部 ✅），但依赖的是实现细节：一旦 `sp.bootstrap`
   改用 `default_rng` 或改变抽样方式，对照就会失效。
   - 建议：`sp.bootstrap(..., indices=I)` 接受用户给定的 B × n 下标矩阵，并在结果中返回所用下标
     （如 `result.indices`），便于与 Stata（`bsample` + 保存的下标）、R 的 `boot.array()` 对照。

2. **D2 bias 的位置不一致。**
   ```python
   b = sp.bootstrap(df, stat, n_boot=999, seed=123)   # 标量统计量 → BootstrapResult
   b.bias                                             # AttributeError；只能 b.boot_distribution.mean() - b.estimate
   j = sp.jackknife(df, stat); j.bias                 # 有
   bv = sp.bootstrap(df, vector_stat, n_boot=999)     # 向量 → EconometricResults
   bv.model_info["bias"]                              # 在 model_info 里
   ```
   - 建议：`BootstrapResult` 加 `.bias`，三种结果用同一个属性名。

3. **D3 序列的 Jarque–Bera 检验。** 第 9 章 `tseries::jarque.bera.test(x)`。StatsPAI 需要：
   ```python
   sp.estat(sp.regress("MSFT ~ 1", data=r), "normality")   # jarque_bera, jb_pvalue, skewness, excess_kurtosis
   ```
   结果与 n(S²/6 + K²/24) 及 Stata 一致，但对一个序列先做回归不直观；`sp.sktest` 名字相近，却是
   D'Agostino 检验。（Cryer–Chan 汇总的 D1 也提到这一点。）
   - 建议：`sp.jbtest(x)` 或 `sp.normality(x)`，直接作用于序列。

## 不是 StatsPAI 的问题

- **书中代码的错误或遗漏，两边都按代码复现：**
  - §8.3 夏普比率：`SRhat = (muhatS - r.f)`，没有像正文公式那样除以 σ̂；`ex8_3_sr` 按代码复现，另给出
    比值 `sr_ratio`。
  - §12.5 用到切点组合权重 `t.vec`，但代码中没有定义；按正文 Σ⁻¹(μ − r_f·1)/1′Σ⁻¹(μ − r_f·1) 补上
    （即 `tangency.portfolio` 的公式），结果与书一致。
  - §9.3 把第三个统计量命名为 `"S.07"`，实际是 H0: μ = 0.10 的统计量（只是标签）。
- **与书中数字不同的原因（都不是数值问题）：**
  - R 的随机数无法在 Python 中复现：§9.3 的 60 个模拟 GWN 收益用 NumPy 重抽（`zcf_data.sim_returns()`，
    写到 `sim60.csv` 给 Stata）；第 8、9 章的 bootstrap 用 `sp.bootstrap` 的重抽样（见 D1）。两边一致，但与书不同。
  - 书中第 9 章五只股票的 VaR bootstrap 连续调用 `boot()`，没有重新 `set.seed`；这里每次都从种子 123 开始。
- **未移植的部分**：第 3、4、6、10、11、13、15 章（矩阵代数复习、理论 ACF、模拟路径、两资产算术、
  禁止卖空的二次规划、组合统计的模拟），§7.6 和 §8.7 的 Monte Carlo、`boot.ci` 区间、所有图形，
  以及第 1 章从 Yahoo 实时下载的价格。
