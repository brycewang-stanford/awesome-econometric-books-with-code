# StatsPAI 问题汇总 — Paccagnini《Macroeconometrics》（De Gruyter, 2026）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面。
- 范围：作者公开代码（GitHub `AlessiaPaccagnini/Macroeconometrics_book`，固定在提交
  `955886402cac`）的第 1–13 章实证例子。脚本在
  [`books/paccagnini-macroeconometrics/`](../books/paccagnini-macroeconometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/paccagnini-macroeconometrics/parity/PARITY.md)。
- 本书所有可与 Stata 对照的数字都一致（没有 ❌/⚠️），所以这里没有"算错的数值"，只有约定差异、
  使用上的不便和缺少的功能。
- 复现数据：`books/paccagnini-macroeconometrics/pa_data.py` 把作者仓库里的数据下载到
  `~/.cache/paccagnini-data`（可用环境变量 `PACCAGNINI_CACHE` 改）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.unitroot(test="adf", lags="aic")` 的默认最大滞后是 `floor(12(T/100)^{1/4})`，而 statsmodels `adfuller(autolag="AIC")` 用 `ceil`；两者选出的滞后阶数会不同（本书第 1 章 3 个序列不同），文档没有提示 | 约定差异，未说明 | 1 |
| B2 | 滚动 / 递推窗口里反复调用 `sp.regress` 时，每个扩展样本都被当成"一次新的设定搜索"，发出 `AssumptionWarning: This is one of N distinct specifications of 'y'`（第 9 章 120 次），属于误报 | 误报的警告 | 9 |
| C1 | ~~没有主成分~~ 撤销：`sp.pca` 在 1.47.0 已有（`sp.pca(df, n_components=)`，Brooks 第 9 章即用它），本书第 8 章脚本仍用 numpy SVD，可改用 `sp.pca` | 撤销 | 8 |
| C2 | 没有 MIDAS（Beta、指数 Almon 权重的非线性 MIDAS；只能用 `sp.regress` 做 U-MIDAS） | 缺功能 | 11 |
| C3 | 没有门限 VAR / 平滑转移 VAR（TVAR、STVAR）及 Hansen sup-LM 线性检验 | 缺功能 | 10 |
| C4 | 没有面板 VAR 和全局 VAR（GVAR：VARX* 国家模型的堆叠、GIRF、GFEVD） | 缺功能 | 13 |
| C5 | `sp.qreg` 没有 statsmodels `QuantReg` 默认的核（Epanechnikov + Hall–Sheather 带宽）三明治标准误，无法复现以 statsmodels 写成的书中的标准误 | 缺功能（小） | 12 |
| C6 | 没有 Amisano–Giacomini 对数得分检验、Clark–West 嵌套模型检验、Giacomini–Rossi 波动检验；`sp.dm_test` 只接受预测误差，不能直接传入任意损失差（如对数得分差） | 缺功能 | 7, 8 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：5 条已修，2 条部分修复，1 条无需改动（已撤销）；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_tsmisc.py` 和 `tests/test_book_dec05_mlsel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | 只改文档，默认不变。docstring 写明默认最大滞后沿用 Stata `dfgls` 的 Schwert 规则，statsmodels 用 ceil(12(T/100)^0.25) 并以 T//2−1−d 为上限，两者选出的阶数可能不同 |
| B2 | 已修 | 告警逻辑是有意的设计，告警文字现在点明滚动或递推重估时用 `with sp.silence("specification_search"):` 关掉 |
| C1 | 无需改动 | 报告已撤销，`sp.pca` 早已存在 |
| C2 | 已修 | 新增 `sp.midas`（另有 `sp.midas_lags`），用 NLS 估计 nealmon 和 nbeta 权重，与 R `midasr` 的 nls 一致，nealmon 的 SSR 为 53.9707252865566，SE 对的是 midasr 的 `vcov()`。我们的 SSR 不大于 R 的，R 的 nls 在自己的容差处提前停止 |
| C3 | 部分修复 | 新增 `sp.tvar` 和 `.linearity_test()`，与 `tsDyn::TVAR` / `TVAR.LRtest` 一致，门限 0.175612932349094，SSR 304.373695660345，LR 47.7746217625736。只支持一个门限（两区制）。平滑转移 VAR 不做，没有能跑的参考实现，tsDyn 只有单变量 LSTAR，书中的版本是书里自定的网格搜索 |
| C4 | 部分修复 | 新增 `sp.panel_var`（FOD 或 FD 变换后做 GMM，要求平衡面板），与 `panelvar::pvargmm` 一致。onestep 0.282116797669910（SE 0.0916522470252851），twostep 0.2476445599198520（Windmeijer SE 0.112953547573053），Hansen J 76.808096456228。全局 VAR 不做，Stata 没有官方命令，CRAN 上只有贝叶斯的 BGVAR，没有频率学派的参考实现 |
| C5 | 已修 | 新增 `sp.qreg(vce="statsmodels")`（Epanechnikov 核 + Hall–Sheather 带宽），在相同系数处与 statsmodels `QuantReg` 的 SE 一致到 1e-12；端到端差异来自 statsmodels IRLS 只收敛到约 1e-6，docstring 已写明 |
| C6 | 已修 | 此前已有 `sp.clark_west` 和 `sp.dm_test(loss_diff=)`。新增 `sp.gw_test`（Giacomini–White 条件检验），与 Stata 算出的 n·R² 一致（lag 工具 7.95278196390877，constant 7.75994257210279）；新增 `sp.fluctuation_test`（Giacomini–Rossi），window = P 时等于 DM 检验，临界值由模拟得到。GW 只支持一步预测 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 约定差异与误报

1. **B1 ADF 的 AIC 选阶上限。** 书用 statsmodels `adfuller(x, autolag="AIC")`，其搜索上限为
   `min(ceil(12 (n/100)^{1/4}), n//2 - 2)`；`sp.unitroot` 默认为 Schwert 的
   `floor(12 (T/100)^{1/4})`（另以 `(T-6)//3` 封顶）。n = 200 时前者是 15，后者是 14，公共样本不同，
   选出的滞后也就不同：
   ```python
   import numpy as np, statspai as sp
   from statsmodels.tsa.stattools import adfuller
   from pa_data import ex                       # books/paccagnini-macroeconometrics/
   c = ex(2).consumption.to_numpy()
   adfuller(c, autolag="AIC")[:3]               # (-1.7432, ..., 6)     lag 6, n = 193
   u = sp.unitroot(c, test="adf", trend="c", lags="aic")
   u.statistic, u.lags, u.n_obs                 # (-1.7667, 3, 196)    lag 3
   sp.unitroot(c, test="adf", trend="c", lags="aic", max_lags=15).lags   # 6，与 statsmodels 一致
   ```
   Stata 的 `dfuller` 没有自动选阶，do 文件按 statsmodels 的规则（上限 15、公共样本）逐阶回归选 AIC，
   结果与 statsmodels、与 `max_lags=15` 的 `sp.unitroot` 完全一致（统计量 −1.7432，滞后 6）。
   差异出现在第 1 章的消费水平、消费差分和协整残差三个序列。
   **建议**：在 `max_lags` 的文档里写明它与 statsmodels `adfuller` 默认上限（ceil、`n//2 - 2`）的区别，
   或提供 `max_lags="statsmodels"` 之类的选项。脚本里已显式传入 `max_lags`。

2. **B2 递推窗口中的"设定搜索"警告误报。** 第 9 章对同一个公式在 60 个扩展样本上各估计一次：
   ```python
   for t in range(60):
       r = sp.regress("y ~ " + " + ".join(names), data=X.iloc[:T0 + t])
   # AssumptionWarning: sp.regress: This is one of 20 distinct specifications of 'y' fitted in this
   # session. Its p-value and confidence interval treat it as the only test; ...
   ```
   这里没有设定搜索（公式不变，只是样本向前扩展），警告会刷屏（第 9 章 120 条）。疑似把
   "样本不同"也算作"不同设定"。**建议**：只在公式（回归元集合）不同时计数，或提供关闭该检查的参数。

## C. 缺少的功能

1. **C1 主成分 / 因子（撤销）。** 第 8 章 FAVAR 需要标准化面板的前 5 个主成分及其载荷（书用 sklearn
   `StandardScaler` + `PCA`）。原先写的“StatsPAI 没有 `pca`”有误：1.47.0 已有 `sp.pca`。脚本目前用 `numpy.linalg.svd`，Stata 端用 `pca`
   的特征向量在 Mata 里算得分，脉冲响应映射回原变量后完全一致。
2. **C2 MIDAS。** 第 11 章的 Beta 与指数 Almon 权重 MIDAS 是非线性最小二乘；StatsPAI 只能用
   `sp.regress` 做无约束 U-MIDAS（已对照 Stata `regress`，一致）。
3. **C3 TVAR / STVAR。** 第 10 章的门限 VAR（门限网格搜索、分区域 OLS、Hansen sup-LM 及其自助法
   p 值）和平滑转移 VAR 都没有 StatsPAI 函数；脚本用书中的 numpy 网格搜索，Stata 端用 Mata 网格，
   两者一致。
4. **C4 面板 VAR、GVAR。** 第 13 章 GVAR 的国家模型只能逐方程 `sp.regress`（与 Stata 一致），
   全局模型的堆叠、广义脉冲响应和 GFEVD 没有对应函数；面板 VAR（组内变换 + 汇总 OLS、按组交互）
   也没有。
5. **C5 `sp.qreg` 的核标准误。** statsmodels `QuantReg.fit()` 默认 `vcov="robust", kernel="epa",
   bandwidth="hsheather"`；`sp.qreg` 的 `vce` 选项（iid / robust / nid / kernel / powell）里没有这一种，
   书中表 12.3 的标准误无法复现（系数一致）。
6. **C6 预测比较检验。** 第 7 章的 Amisano–Giacomini（对数得分差的 DM 型检验）、第 8 章的
   Clark–West（嵌套模型 MSPE 调整）和 Giacomini–Rossi 波动检验都要手写。`sp.dm_test(e1, e2)` 只能
   由误差算 `|e|^power` 损失，无法传入现成的损失差序列；若允许 `loss_diff=` 参数，AG 检验即可复用。

## 不是 StatsPAI 的问题

- **书中代码的问题（脚本按"书的意图"或"正确做法"处理，并在笔记本中说明）：**
  - 第 8 章 `rolling_forecasts` 只把最近一期观测放进 VAR(12) 的状态向量，第 2–12 阶滞后为 0，
    "VAR(12)"预测实际只用了一阶系数；脚本改用 `sp.var(...).forecast(1)` 的正确预测，所以 RMSE 和
    Clark–West 统计量与书不同。
  - 第 2、6 章读 FRED-QD 时日期标签错位（从 1959Q3 的行起却标作 1960Q1）；样本行不变，结果不受影响。
  - 第 2 章 `coint_johansen(det_order=1)` 先对数据去趋势，不是 Johansen 五种确定项设定中的任何一种，
    其迹统计量（24.97、2.76）在 Stata 中没有对应；脚本报告 `trend(constant)` 与 `trend(rtrend)` 两种。
  - 第 5 章的哑观测先验与教科书不同：所有自身滞后的先验均值都是 1；λ₂ 未被使用；常数项的哑观测是
    λ₄ = 10⁵（把常数钉在 0）。脚本照书复现。
  - 第 7 章正文说有 84 个预测起点，按书中代码与数据实际是 85 个。
- **约定差异（已在脚本中按书的约定设置）：**
  - statsmodels 的 HAC 协方差没有 N/(N−K) 小样本因子；`sp.regress(robust="newey")` 等同 Stata
    `newey`（有该因子，且忽略 `hac_small=False`，文档已写明），书的约定需用
    `robust="hac", hac_small=False`。
  - `sp.johansen(lags=k)` 的 `lags` 是滞后差分的个数，等于 Stata `vecrank, lags(k+1)`（文档已写明）。
  - 书的 DM 检验在 0 阶用 `np.var(ddof=1)`、在 k 阶用重叠样本均值；`sp.dm_test` 各阶都除以 n
    （教科书公式），统计量在小数点后第二位不同，两者都打印。
  - VAR 的 Cholesky 脉冲响应：书用自由度调整的 Σ（T−p−Kp−1），对应 `sp.irf(sigma_df="unbiased")`
    与 Stata `var, dfk`。
- **Stata 侧的坑（记录备查）：** Mata 中冒号运算符的优先级低于普通运算符
  （`a :- b - c` 被解析为 `a :- (b - c)`）；`import delimited` 默认把小数读成 float，须加
  `asdouble`；`local x : list a - t` 中的 `t` 是宏名而不是字面量。
