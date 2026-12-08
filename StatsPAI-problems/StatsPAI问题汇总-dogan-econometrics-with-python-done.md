# StatsPAI 问题汇总 — Doğan & Taşpınar《Introduction to Econometrics with Python》

- 原书：<https://osmdogan.github.io/Python_Book/>（Stock & Watson 的 Python 配套书，代码用 statsmodels、linearmodels、scikit-learn）。
- 本仓库：[`books/dogan-econometrics-with-python`](../books/dogan-econometrics-with-python/)，第 11–28 章（网站编号；第 1–10 章是 Python 入门，第 29 章和附录没有可比对的计算）。
- 测试版本：StatsPAI **1.47.0**（PyPI 最新版；2026-12-03 核对过 StatsPAI 仓库 `[Unreleased]`，下面的问题都还没有修），对照 Stata 18 MP。
- 结果：**368 项中 356 项完全一致，另 9 项是蒙特卡洛覆盖率（在蒙特卡洛误差内一致），3 项 ⚠️ 相差在 1e-3 以内（2 项是 StatsPAI 优化停得早，1 项是 Stata 停得早），0 项 ❌**，见 [`PARITY.md`](../books/dogan-econometrics-with-python/parity/PARITY.md)。
  **没有发现 StatsPAI 算错的数字**；两个 StatsPAI 一侧的 ⚠️ 都是优化/迭代停得早，差别在 1e-3 以内。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 20 条逐条处理完毕：16 条已修，1 条不改，1 条此前已修，2 条无需改动；“不是 StatsPAI 的问题”各节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_mlsel.py`、`tests/test_book_dec05_garch.py`、`tests/test_book_dec05_formula.py`、`tests/test_book_dec05_ols.py`、`tests/test_book_dec05_stats.py`、`tests/test_book_dec05_tsmisc.py`、`tests/test_book_dec05_var.py` 和 `tests/test_book_dec05_matching.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修 | ⚠️ 数值变化。`sp.shrinkage(method="lasso")` 的 CV 搜索容差改为 1e-6，l3 为 62.86484421022538，Stata `lasso` 为 62.8648442102237。所选惩罚不变 |
| 2 | 已修 | `sp.garch` 的一般路径最后加了牛顿精修。WILL500IND 上我们的对数似然比 Stata 高 8.3e-9，Stata 收紧容差后仍停在 omega .00661619，所以那个期望值不是最优点。剩下的稳健标准误差别（.0020713 对 .0020715）是 Stata 的 N/(N−1) 因子，`vce="robust"` 默认仍按 rugarch 不乘；新增 `sp.garch(..., ssc="stata")` 乘 N/(N−1)，复现 Stata `arch, vce(robust)` 的 e(V) 因子（Stata 内部核对到 5e-13）|
| 3 | 已修 | ⚠️ 数值变化。`I(c == 3)` 这类项里的变量按连续变量处理，默认 `sp.margins` 会报出 c 这一行：dy/dx 0.123850477822548（SE 0.0185341834363193），与 Stata 一致 |
| 4 | 无需改动 | 既定决定：`sp.iv` 默认 `small=True` 不改，`summary()` 会提示 |
| 5 | 已修 | `predict(newdata)` 用拟合时记录的因子水平重建编码，公式同时有 `C()` 和 `I()` 时也能预测，结果等于手算的 `norm.cdf(xb)` |
| 6 | 已修 | `sp.pca` 接受变量数多于观测数，秩之外的特征值为 0，新增 `PCAResult.rank`。`sp.factor` 仍拒绝这种情形 |
| 7 | 此前已修 | `sp.lincom` 的报错已点名 `np.float64` 并说明原因（系数的函数不是线性的） |
| 8 | 已修 | 接口不变。把没调用的 `residuals` / `fitted_values` 当数据用时立即报 `TypeError`，提示写成 `result.residuals()` |
| 9 | 已修 | `TTestResult.groups` 的索引保留原分组值，现为 `[0, 1, "combined"]`；`sdtest`、`prtest` 的 `by=` 也一样 |
| 10 | 无需改动 | patsy 的项排序约定，数值相同 |
| 11 | 已修 | 告警逻辑是有意的设计，告警文字现在点明用 `with sp.silence("specification_search"):` 关掉 |
| 12 | 已修 | 只改文档。`window` 按删除缺失后的完整行计数，并写明与 Stata 按时期计数的区别 |
| 13 | 已修 | `sp.shrinkage` 新增 `foldid=`，Notes 给出复现 scikit-learn 结果的写法。另加 CV 定义开关的建议没有采纳 |
| 14 | 已修 | `structural_break(method="sup-f")` 新增 `candidates=` 和 `vce="hac"`（`hac_lags=`），文档写明 F 路径、`sup_wald` 和 `sup_break`。F 统计量与 strucchange `Fstats` 一致：19.881603313992503，NeweyWest lag 3 时 13.316894406538655 |
| 15 | 已修 | 新增 `VARResult.portmanteau(lags, adjusted)`，与 R `serial.test` 一致（PT.asymptotic 19.55502133284） |
| 16 | 已修 | 新增 `GARCHResult.normality_test()`（标准化残差的 Jarque–Bera），与 R `tseries::jarque.bera.test` 一致（23.4451348923）。新增单变量 `sp.jarque_bera`，与 R `tseries::jarque.bera.test` 和 statsmodels 一致到 1e-14，与 `normality_test()` 共用实现 |
| 17 | 已修 | `sp.bal_tab` 新增 `binary="std_sample"`，用 n−1 方差，合并分母时即 Imbens–Rubin normalized difference（0.733333333333333）。默认不变 |
| 18 | 已修 | `sp.pwcorr(covariance=True)` 与 Stata `correlate, covariance` 一致；未知的 `output=` 现在报错。另新增 `sp.ecdf` |
| 19 | 不改 | `scipy.stats` 已经提供这些分布函数。唯一与 Stata 有关的需求是在 `sp.stata` 里写 `display normal(2)`，属于翻译模块，本轮没有做 |
| 20 | 已修 | 此前已保留 Gram 矩阵提速。`sp.shrinkage` 的 lasso 网格搜索现在用 strong rule 筛选预测变量，并对筛掉的变量检查 KKT 条件。目标函数相对差在 1e-13 以内，选出的惩罚不变；路径计算的 CPU 时间降到 1/1.6 到 1/4，整次 CV 快 1.7 倍。CV 表的 RMSPE 最多变动 8.7e-9（相对）。最终报告的拟合不做筛选 |
| 不是 StatsPAI 的问题 | 无需改动 | Stata 一侧和原书的问题，详见各章 |

## 总览（按严重程度）

| # | 问题 | 类型 | 章 |
|:-:|---|---|:-:|
| 1 | `sp.shrinkage(method="lasso")` 交叉验证时训练折的收敛容差只有 1e-4，CV RMSPE 最多差 9e-4（所选惩罚不变） | 数值精度 ⚠️ | 24 |
| 2 | `sp.garch(dist="t")` 在梯度范数 2e-4 处停止，估计值差 3e-5、稳健标准误差 1.3e-4 | 数值精度 ⚠️ | 27 |
| 3 | `sp.margins` / `sp.margins_at` 漏掉同时以线性项和 `I()` 项进入模型的变量；默认 `dydx(*)` 时**静默**少一行 | 静默行为 | 21 |
| 4 | `sp.iv` 默认 `small=True`，而 Stata `ivregress` 默认大样本；照 Stata 写 `robust="robust"` 得到的是 `ivregress ..., small` 的标准误（summary 有提示） | 默认值 | 22 |
| 5 | `result.predict(newdata)`：公式同时有 `C()` 和 `I()` 项时报错（`C()` 列丢失） | 报错 | 21 |
| 6 | `sp.pca` 拒绝变量数多于观测数（k > n）的数据 | 报错 | 24 |
| 7 | `sp.lincom` 遇到 `np.float64(...)` 时，报错说“系数相乘”，看不出真正原因 | 报错信息 | 18 |
| 8 | `residuals` / `fitted_values` 是方法而不是属性，误用时的报错看不出原因 | 报错信息 | 23 |
| 9 | `TTestResult.groups` 把分组取值变成字符串（`'0.0'`），`.loc[0.0]` 报 `KeyError` | 易用性 | 13 |
| 10 | 公式中 `C()` 因子项总排在数值变量之前，与书写顺序无关 | 易用性 | 23 |
| 11 | 滚动/递推重估与断点搜索时，每次拟合都触发“设定搜索”警告 | 易用性 | 25 |
| 12 | `sp.rolling` 的 `window` 按完整观测计数，文档未写明 | 文档 | 25 |
| 13 | `sp.shrinkage` 不能指定折（无 `foldid=`），CV 的定义固定，复现不了 scikit-learn 的做法 | 缺功能 | 24 |
| 14 | `sp.structural_break` 没有 HAC、不能给候选断点、不返回 F 路径 | 缺功能 | 25 |
| 15 | VAR 没有多元 portmanteau 检验（statsmodels `test_whiteness`） | 缺功能 | 27 |
| 16 | 没有单变量 Jarque–Bera 检验；`GARCHResult` 没有残差正态性检验 | 缺功能 | 27 |
| 17 | 二值协变量的 normalized difference 不能用样本方差（`bal_tab` 用 p(1−p)） | 缺功能 | 23 |
| 18 | 没有协方差矩阵函数（`correlate, covariance`） | 缺功能 | 13 |
| 19 | 没有概率分布函数（`normal()`、`chi2()` 等；scipy 已足够，优先级低） | 缺功能 | 12 |
| 20 | k > n 时 lasso 交叉验证很慢（2059 列 10 折约 40 分钟） | 性能 | 24 |

不是 StatsPAI 的问题（详见各章）：Stata `arima` 和 `arch` 的默认收敛标准停得早（第 25、27 章用更严格的容差）；
Stata `lasso` 在 k > n 时最终拟合未到最优（第 24 章，scikit-learn 与 StatsPAI 一致）；
Stata 在虚拟变量陷阱中删去的变量与 StatsPAI 不同（第 16 章，同一模型）；
以及原书正文与代码中的若干笔误（第 12、13、16、18、22、25 章）。

---

以下按章节列出复现代码、两边的数字和推测原因。

## 第 11–13 章：数据、概率、统计

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即最新发布版），对照 Stata 18 MP。
- 范围：网站编号第 11 章（Economic Questions and Data）、第 12 章（Review of Probability）、
  第 13 章（Review of Statistics），即 Stock & Watson 第 1–3 章的配套内容。附录 A（加州学区地图）未做。
- 结果：**22 项完全一致**（相对误差 ≤ 1e-4，绝大多数为 0 或 1e-15 量级），另有 9 项置信区间
  覆盖率模拟（Stata 自己抽随机数）在 3 个蒙特卡洛标准误之内一致（🎲）。
  脚本在 `books/dogan-econometrics-with-python/ch11_*.py`、`ch12_*.py`、`ch13_*.py`。

### A. 算错的数值

本范围内**没有发现** StatsPAI 算错的数值。用到的 StatsPAI 函数：`sp.sumstats`（含
`percentile_method="stata"`、`skewness`、`kurtosis`）、`sp.collapse`（`(sd)`）、
`sp.ttest(..., by=, unequal=True)`（均值、标准差、Satterthwaite 自由度、t、p）、
`sp.pwcorr`、`sp.stata("correlate ..., covariance")`，全部与 Stata 相同。

### B. 运行报错 / 静默行为

1. **`TTestResult.groups` 的行标签被转成了字符串。** `by` 变量是数值 0/1（本书 `female` 是
   float 0.0/1.0）时，`groups.index` 是 `['0.0', '1.0', 'combined']`（整数列则是
   `['0', '1', 'combined']`），所以 `tt.groups.loc[0.0]` 报 `KeyError: 0.0`，只能用
   `iloc`。最小复现：

   ```python
   d = pd.DataFrame({"x": np.arange(10.), "g": [0, 1] * 5})
   sp.ttest(d, "x", by="g").groups.index.tolist()   # ['0', '1', 'combined']
   ```

   建议：保留分组变量原来的取值（`combined` 行可单独放，或用 MultiIndex / 单独属性）。
   不影响数值，属于易用性问题。

### C. 缺功能（本书中用别的写法绕过）

1. **没有协方差矩阵函数。** 本书例 13.8 需要样本协方差（Stata `correlate x z, covariance`）。
   `sp.pwcorr` 只给相关系数，没有 `covariance=True` 之类的选项；目前只能走
   `sp.stata("correlate x z, covariance", data=df)`（结果正确，0.481416… 与 Stata 相同）。
   建议：`sp.pwcorr(..., covariance=True)` 或 `sp.corr(..., cov=True)`。
2. **没有概率分布函数**（Stata 的 `normal()`、`invnormal()`、`chi2()`、`ttail()`、`F()`、
   Mata `Quadrature()`）。第 12 章几乎全是分布函数与数值积分，只能用 `scipy.stats` /
   `scipy.integrate`（与原书相同）。scipy 已经足够，优先级很低；如果想让 `sp.stata` 覆盖
   更多 Stata 语法，可以考虑支持 `display normal(2)` 这类表达式。

### 不是 StatsPAI 的问题（原书的问题）

1. 第 11 章正文说香烟面板是 48 州 × 1985–1995 共 528 个观测，但作者数据仓库里的
   `cig_ch12.xlsx` 只有 1985 和 1995 两年，共 96 个观测。
2. 第 12 章例 12.28 正文说 $P(Y\ge 2)$（$Y\sim N(0,1)$）大于 $P(X\ge 2)$（$X\sim t_5$），
   实际相反：0.0228 < 0.0510（t 分布尾部更厚，正文下一句的解释也与此一致）。
3. 第 13 章表 13.2 下方正文说 1996、2015 年的工资差距是 \$2.05 和 \$4.19，这是置信区间下限；
   差距本身是 \$2.567 和 \$5.016（与表中一致）。
4. 第 12 章伯努利 1000 次抽样没有设随机种子，结果不可复现；本书版本固定为种子 123。


## 第 14–17 章：一元与多元回归、检验

StatsPAI 1.47.0，Stata 18 MP。第 14–17 章共 45 个比对，全部 ✅，没有发现 StatsPAI 算错的数字，也没有缺失的函数。

### 一、StatsPAI 的问题

无。

用到的函数：`sp.regress`（经典与 HC1 标准误、无常数项 `y ~ x - 1`、布尔型回归元）、`sp.test`（`"a=0, b=0"`、`"a=b"`、`"a = 数值, b = 数值"`）、`sp.sumstats`（`percentile_method="stata"`）、`sp.regtable`、`.residuals()`、`.fitted_values()`、`.conf_int()`、`.tvalues`、`.pvalues`、`.diagnostics`。

### 二、不是 StatsPAI 的问题

#### 1. 虚拟变量陷阱：Stata 删去的是 `midwest`，StatsPAI 删去的是 `west`

```stata
import excel ch8_cps.xlsx, firstrow clear
regress ahe yrseduc female northeast midwest south west
* note: midwest omitted because of collinearity.
```

```python
sp.regress("ahe ~ yrseduc + female + northeast + midwest + south + west", data=cps)
# UserWarning: west omitted because of collinearity
```

四个地区虚拟变量加常数项完全共线。StatsPAI 按公式顺序删去最后一个（`west`），并给出警告；Stata 的 `regress` 在这里删去的是 `midwest`，不是最后一个。两者是同一个模型的不同参数化：`yrseduc`、`female` 的系数、R²、SER 以及 northeast − south 的差都完全一致（`sec16_6_trap` 比较的就是这些不依赖基准组的量）。

如果想让 StatsPAI 的结果逐项对上 Stata，需要复现 Stata 选择删除变量的规则；目前没有必要。

#### 2. 书中代码的小错误（不影响 StatsPAI）

第 16 章计算 SER 和调整 R² 时用 `k = result2.k_constant`。statsmodels 的 `k_constant` 是 1（表示模型有常数项），不是回归元个数 2，所以书里 Model 2 的 SER 除以 418 而不是 417：书中 SER = 14.447、调整 R² = 0.4251，正确值是 14.464 和 0.4237（与 Stata 的 `e(rmse)`、`e(r2_a)` 相同）。脚本中已注明。


## 第 18–19 章：非线性回归、评估研究

StatsPAI 1.47.0，Stata 18 MP。第 18 章 44 个、第 19 章 25 个结果全部与 Stata 一致
（69 ✅ · 0 ⚠️ · 0 ❌）。没有算错的数字，只有一处易用性问题。

### 一、易用性

#### 1. `sp.lincom` 收到 `np.float64(...)` 字样的系数时，报错信息有误导

用 f-string 把 NumPy 标量拼进表达式时，`repr` 得到的是 `np.float64(0.0953...)`，
不是数字本身：

```python
import numpy as np, statspai as sp
r = sp.regress("testscr ~ np.log(avginc)", data=ca, robust="hc1")
sp.lincom(r, f"{np.log(1.1)!r}*np.log(avginc)")
# MethodIncompatibility: 'np.float64(0.09531017980432493)*spcoef1zz' ...
#   multiplies coefficients together; test and lincom take linear combinations only
```

表达式里只有一个系数，并没有“系数相乘”；真正的原因是解析器不认识
`np.float64(...)`。用 `float(np.log(1.1))` 就能正常得到 3.4712（SE 0.1331，与 Stata
`lincom 0.09531017980432493*lavginc` 相同）。

建议：报错时指出无法识别的记号（`np.float64(`），或者直接接受
`np.float64(<数字>)` 这种写法（NumPy 2 下 `repr` 的默认形式，用户很容易碰到）。

### 二、不是 StatsPAI 的问题

- `sp.lincom(r, "(18**2-20**2)*x")` 不接受系数里的算术表达式。Stata 的
  `lincom (18^2-20^2)*mpg` 同样报错（r(131)），两边行为一致，只能先算好数字再传入。
- 书中正文的两个数字与数据不符，与 StatsPAI 无关：第 18 章模型 6 的交互项联合 F 检验，
  正文写约 2.19，实际是 2.69（p = 0.046，与 Stock & Watson 表 8.3 一致）；模型 5 中
  STR 从 20 降到 18 的效果，正文用四舍五入后的系数算得 3.3，未舍入的系数给出 3.0。


## 第 20–21 章：面板数据、二元因变量

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即当前最新版），对照 Stata 18 MP。
- 范围：第 20 章（面板数据，fatality 数据）与第 21 章（二元因变量，HMDA 数据）。
  脚本：`books/dogan-econometrics-with-python/ch20_panel_data.py`、`ch21_binary_dependent_variable.py`。
- 结果：**64 项全部一致**（第 20 章 20 项，第 21 章 44 项；相对误差 ≤ 1e-4）。
  原书 Table 21.9 的六个概率差（0.083、0.060、0.068、0.055、0.066、0.055）也完全重现。

### A. 算错的数值

本范围内**没有发现** StatsPAI 算错的数值。

### B. 静默行为 / 运行报错

1. **B1 `sp.margins` / `sp.margins_at` 漏掉同时以线性项和 `I()` 项进入模型的变量；默认 `dydx(*)` 时是静默漏掉。**

   原书第 21 章模型 5 的写法是 `chist + ... + I(chist==3) + I(chist==4) + ...`（statsmodels 公式）。
   在 StatsPAI 中，只要某变量出现在 `I()` 里，它就从「模型变量」列表中消失，即使它另有一个线性系数：

   ```python
   import statspai as sp
   from dg_data import read            # books/dogan-econometrics-with-python
   h = read("hmda.csv")
   m = sp.probit("deny ~ pirat + chist + I(chist == 3)", data=h, robust="robust")
   sp.margins(m, h, method="ame")                       # 只有 pirat 一行，chist 被静默略去
   sp.margins(m, h, method="ame", variables=["chist"])  # MethodIncompatibility: ['chist'] do not enter the model
   sp.margins_at(m, h, at={"chist": [2.0]})             # 'chist' is not in the model ... r(322)
   ```

   期望：`chist` 是模型变量。`dydx(chist)` 应穿过所有含 `chist` 的项求导（`I(chist==3)` 处处导数为 0，
   故 dy/dx 只来自线性项），`at(chist=...)` 应同时重算 `I(chist==3)`——这正是 docstring 所说
   「rebuild the design from the fitted formula」的情形。对应的 Stata 写法 `c.chist i.chist3`
   要求用户自己维护两个变量，不能直接对照数值；本书改用显式虚拟变量列 `chist3`…`chist6`
   （Stata 同样）后 64 项全部一致。最需要修的是默认 `dydx(*)` 的**静默**遗漏：用户得到一张少了一行的表而没有任何提示。

2. **B2 `result.predict(newdata)`：公式里同时有 `C(因子)` 与 `I()` 项时，新数据的设计矩阵丢掉 `C()` 列而报错。**

   ```python
   import pandas as pd
   h["lvrat_s"] = pd.cut(h["lvrat"], [0, .799, .95, 1.95], labels=["low", "medium", "high"])
   new = pd.DataFrame({"pirat": [.3, .3], "chist": [2., 2.], "lvrat_s": ["medium", "medium"]})
   sp.probit("deny ~ pirat + chist + C(lvrat_s)", data=h).predict(new)                   # 正常：[0.1091, 0.1091]
   sp.probit("deny ~ pirat + chist + C(lvrat_s) + I(chist == 3)", data=h).predict(new)  # 报错
   # MethodIncompatibility: predict(): rebuilding the formula on this data gives design columns
   # ['Intercept', 'I(chist == 3)[T.True]', 'pirat', 'chist'], but the model has
   # ['Intercept', 'C(lvrat_s)[T.medium]', 'C(lvrat_s)[T.high]', 'I(chist == 3)[T.True]', 'pirat', 'chist']
   ```

   重建出的列里 `C(lvrat_s)` 整个不见了（不是缺某个水平），说明加了 `I()` 项后走的重建路径没有带上因子水平信息
   （`_levels`）。原书 Table 21.9 正是用 statsmodels 的 `model5.predict(X_new)` 在这种公式上做预测，
   statsmodels 可以，StatsPAI 不行。建议：`I()` 项与 `C()` 项共存时沿用训练时的因子水平；
   `I(条件)` 在新数据中只取一个值时也应按训练时的 `[T.True]` 列编码。

### C. 缺功能

无（本范围用到的 `sp.panel` fe/re、`sp.feols` 吸收年份、`sp.probit`/`sp.logit` 稳健标准误、
`sp.margins`（`ame`/`mem`）、`sp.margins_at(contrast="first")`、`sp.test`、AIC/BIC/伪 R² 都齐全）。

### 不是 StatsPAI 的问题（与原书数字不同的原因）

- 原书第 20 章用 `linearmodels` 的 `PanelOLS(..., cov_type="clustered")`，其聚类标准误**不做**小样本校正；
  Stata `xtreg, fe vce(cluster)` 与 StatsPAI 都乘 √(G/(G−1)·(N−1)/(N−K))。因此系数与原书相同，标准误略大
  （例如州固定效应模型 beertax：原书 0.2892，Stata/StatsPAI 0.2919）。原书 `wald_test` 报 χ²，这里对照 Stata `test` 的 F。
- 原书把 `EntityEffects + TimeEffects` 传给 `linearmodels.RandomEffects`，后者忽略这两项，实际估计的是普通随机效应模型
  （`xtreg, re`）；本书按此对照。
- 原书第 21 章模型 6 的 `f_test` 报 F = 0.25835（statsmodels 的 HC1 协方差），Stata `test` 报 χ²(2) = 0.5165（F = χ²/2 = 0.2582），
  差别来自稳健协方差的有限样本因子，不是 StatsPAI 问题。


## 第 22–23 章：工具变量、实验与准实验

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，当前最新），对照 Stata 18 MP。
- 结果：**43 项全部一致**（第 22 章 22 项，第 23 章 21 项；相对误差 ≤ 1e-4）。
  脚本：`books/dogan-econometrics-with-python/ch22_instrumental_variables.py`、`ch23_experiments.py`。

### A. 算错的数值

本范围内**没有发现** StatsPAI 算错的数值。

### B. 与 Stata 默认值不同 / 容易用错的接口

1. **`sp.iv` 默认 `small=True`，而 Stata `ivregress` 默认是大样本（z / χ²）。**
   直接把 `ivregress 2sls y w (x = z), vce(robust)` 翻成 `sp.iv("y ~ w + (x ~ z)", data=d, robust="robust")`，
   得到的是 Stata `ivregress ..., small vce(robust)` 的结果：标准误多乘了 √(N/(N−K))，并用 t 分布。
   - 复现（香烟需求，1995 年，48 个州）：`sp.iv("np.log(packpc) ~ np.log(rincome) + (np.log(rprice) ~ salestax)", data=c95, robust="robust")`
     → `np.log(rprice)` 的 SE = **0.372303**；Stata `ivregress 2sls lpackpc lrincome (lrprice = salestax), vce(robust)` → **0.3604804**。
   - 加 `small=False` 后完全一致（0.3604805，z = −3.1718）。
   - 另一个组合：`robust="hc0"`（不写 `small`）给出 HC0 标准误但仍用 t(N−K) 推断，
     标准误与 Stata 相同、p 值和置信区间却不同，对应不到任何 Stata 命令。
   - `summary()` 里有一句提示（"Stata's ivregress default is large-sample … sp.iv(..., small=False)"），
     所以不算静默错误；但 `model_info` 和 `vce="robust"` 的写法都看不出这一点。建议：默认值与 `ivregress` 一致
     （`small=False`），或在 `robust=` 与 Stata 选项的对照表里写明。`sp.ivreg(..., robust="robust")` 同样是 0.372303。

2. **公式中 `C(...)` 因子项总排在数值变量之前，与书写顺序无关。**
   `sp.regress("score ~ C(stark) + experiencek + C(schoolidk)", ...)` 的系数顺序是
   `Intercept, C(stark)[…], C(schoolidk)[…], experiencek`（patsy / statsmodels 也是这个规则），
   而 Stata `regress score aide small experiencek i.schoolidk` 把 `experiencek` 放在学校虚拟变量之前。
   数值完全相同，只是按位置对照时要把 Stata 变量表改成同样顺序。建议在文档里写明（或提供保持书写顺序的选项）。

3. **`residuals` / `fitted_values` 是方法，`params` / `std_errors` 是属性。**
   照 statsmodels 的习惯写 `d["e"] = res.residuals` 会把绑定方法存进 DataFrame，之后
   `sp.regress("e ~ ...")` 报「the outcome 'e' holds text (dtype object)」，错误信息看不出原因。
   `ax.plot(x, res.fitted_values)` 则报 x、y 维度不一致。建议改成属性，或在这两种报错里提示「residuals 是方法，需要加 ()」。

### C. 缺功能（本书中用别的写法绕过）

1. **没有按样本方差计算的「标准化差异」（Imbens–Rubin normalized difference）用于二值协变量。**
   书中表格：(x̄₁ − x̄₀) / √((s₁² + s₀²)/2)，s² 为样本方差。
   `sp.bal_tab(..., binary="std", s_d_denom="pooled")` 对二值变量用 √(p(1−p))（R cobalt 的约定），
   结果略有不同（`public`：0.1145 对 0.11437；`bank`：−0.1034 对 −0.10330）；
   `sp.did_balance` 按区块（每个单位一行）计算，样本也不同。本书改用 `sp.sumstats(by="D")` 取均值与标准差后手算。
   建议：`bal_tab` 增加「二值变量也用样本方差」的选项，或在 `sp.balance_table` 中报告 normalized difference。

### 不是 StatsPAI 的问题

- 书中 `smf.ols(...).fit(vcov="HC1")`（第 22 章 AJR 部分）里的 `vcov` 参数会被 statsmodels 忽略，
  实际是普通标准误；本仓库按书实际算出的结果复现（Stata `regress` 不加 `robust`）。
- 书中双向固定效应用 `linearmodels.PanelOLS(cov_type="clustered")`，默认不做小样本校正；
  本仓库与 Stata `reghdfe ..., vce(cluster)` 对照（G/(G−1)·(N−1)/(N−K)），所以书中这几个标准误略小。
- 区块虚拟变量与按区块聚类同时出现时（第 23 章事件研究的 OLS 写法），区块虚拟变量的聚类标准误在数值上为 0
  （StatsPAI 约 1e-11，Stata 约 1e-14），两边都是数值噪声，只对比领先/滞后项和月份效应。


## 第 24 章：多回归元预测与大数据

- 测试版本：StatsPAI 1.47.0（仓库 `.venv`），对照 Stata 18 MP。
- 脚本：`books/dogan-econometrics-with-python/ch24_big_data.py`，Stata 参照 `stata/ch24.do`。
- 结果：ch24 共 20 个例子：18 ✅ · 2 ⚠️ · 0 ❌。两个 ⚠️：`sec24_5_large_lasso_cv`（StatsPAI 交叉验证容差 1e-4，见 A1）；`sec24_8_vlarge_lasso`（Stata 一侧最终拟合未收敛到最优，见下文 Stata 侧说明，StatsPAI 正确）

### A. 算错的数值

**A1. `sp.shrinkage(method="lasso")` 交叉验证时的收敛容差太松，交叉验证 MSPE 精度只有约 1e-3（⚠️，不影响所选惩罚）**

`sp.shrinkage` 在搜索网格时用 scikit-learn `lasso_path` 的默认容差 `tol=1e-4`（相对于 y'y 的对偶间隙），只有最终报告的拟合用 `1e-8`。大情形（n=1966，k=816）75 个惩罚的 10 折交叉验证 RMSPE 中，有 3 个与 Stata 18 `lasso`（默认容差）相差超过 1e-4：

| 网格点 | Stata | StatsPAI 1.47.0 | 相对差 | 用 `tol=1e-10` 重算 |
|---|---:|---:|---:|---:|
| l3 | 62.864844 | 62.921118 | 9.0e-4 | 62.864844 |
| l74 | 40.747113 | 40.752349 | 1.3e-4 | 40.750280 |
| l75 | 40.791507 | 40.796832 | 1.3e-4 | 40.794536 |

复现：`sp.shrinkage(train, "testscore", xl, method="lasso", penalty=grid)`，比较 `fit.cv["rmspe"]`；Stata 参照见 `stata/ch24.do` 的 `cv_pen`。用 `tol=1e-10` 重跑同样的折循环（脚本 `lasso_path(..., tol=1e-10)`），l3 与 Stata 完全一致。两边选出的惩罚相同（第 55 个点），最终拟合（1e-8）的样本内、样本外 RMSPE 与 Stata 一致（✅）。

建议：网格搜索也用较紧的容差（例如 1e-7 或相对 1e-6），或开放 `tol=` 参数；默认的 1e-4 使 CV 曲线在高惩罚端偏差接近 0.1%。

### B. 缺功能 / 报错

**B1. `sp.pca` 拒绝变量数多于观测数的数据（k > n）**

本章“very large”情形有 2059 个预测变量、1966 个样本内观测。相关矩阵的秩是 1965，主成分照样有定义（scikit-learn 的 `PCA`、Stata 的 `pca` 都能算）；`sp.shrinkage(method="pcr")` 也能算（用的是 SVD）。但 `sp.pca` 直接报错：

```python
sp.pca(vtrain, xv)   # 1966 行 × 2059 列
# DataInsufficient: sp.pca: 1966 complete rows for 2059 variables.
#   -> recovery: Use fewer variables or more observations.
```

Stata：`pca V_* if insample, components(20)` 正常给出 `e(Ev)`（前 20 个特征值的份额与 numpy SVD 一致，见 PARITY 中 `sec24_6_vlarge_scree`）。

建议：k > n 时改用标准化数据矩阵的 SVD（特征值 = 奇异值² / (n−1)），只在 n < 2 时拒绝；或至少给出 warning 而不是报错。脚本目前用 `np.linalg.svd` 绕过。

**B2. `sp.shrinkage` 不能指定折（fold）分配**

`sp.shrinkage` 只有 `shuffle=False`（按行序切成连续块，等同 scikit-learn `KFold`）和 `shuffle=True, seed=`（随机）。`sp.glmnet` 有 `foldid=`，`sp.shrinkage` 没有。要和别的软件、别的书（例如分层或按学区分组的折）逐个数字对照，需要 `foldid=`（列名或整数数组）。本章恰好是连续块，所以没有受影响。

**B3. `sp.shrinkage` 的交叉验证定义固定为“每折重新标准化 + 截距 + 汇总 SSE”，无法复现书中的做法**

书（以及 Stock & Watson 配套的 scikit-learn 代码）先在全部样本内数据上标准化一次，各折不带截距，`RidgeCV`/`GridSearchCV` 取十折 RMSE（或 MSE）的平均。`sp.shrinkage` 的文档写明了它的做法（这是更正确的定义），但没有开关可以复现书中的数字，因此 CV 选出的参数与书不同：大情形 ridge 2239（书 1413）、lasso alpha 1.06（书 0.9）、PCR p=45（书 51）。建议：加一个 `cv_score="pooled" | "mean_fold_rmse" | "mean_fold_mse"` 和 `restandardize=True/False` 之类的选项，或在文档里给出复现 scikit-learn 结果的配方。（不是错误，优先级低。）

### C. 性能

**C1. `sp.shrinkage(method="lasso")` 在 k > n 时交叉验证很慢**

very large 情形（n=1966，k=2059），默认 100 个惩罚的网格，10 折交叉验证用时 **2411 秒**（Apple M 系列，单进程）。原因：`_path` 在 k > n 时 `precompute=False`，scikit-learn 的 `lasso_path` 对高度共线的 2059 列做坐标下降，最小的那些惩罚收敛很慢。只搜索前 75 个惩罚（到最大惩罚的 1/176）时，整章脚本约 17 分钟。Stata 18 `lasso` 同样慢：大情形（816 列）75 个惩罚每折约 110 秒；very large 情形的完整路径要几个小时，因此 Stata 参照只核对第 50–62 个网格点。

建议：使用 strong rule / 活跃集筛选（glmnet 的做法），或者在网格搜索阶段对很小的惩罚提前停止（CV 误差已开始上升时）。

### 不是 StatsPAI 的问题（Stata 一方）

- **Stata `elasticnet linear ..., alpha(0)`（即 ridge）在 816 个高度共线的预测变量上极慢。** 一折、16 个惩罚、`tolerance(1e-10)` 超过 30 分钟仍未结束，因此 Stata 参照中的 ridge 改用 Mata 闭式解 `b = (Z'Z + penalty·I)^(-1) Z'(y − ȳ)`；在小例子上 `elasticnet` 与闭式解一致到所有位数。
- **Stata `lasso` 默认会先剔除“共线”的协变量**（`note: L_x_19 omitted because of collinearity`，第 1 折的训练样本），这改变了 lasso 问题本身；StatsPAI/scikit-learn 保留所有列。Stata 参照中加了 `collinear` 选项以保持同一问题。
- 惩罚尺度对应关系（已核对）：`sp.shrinkage` 的 ridge 惩罚 P（作用于 SSR）= scikit-learn `Ridge(alpha=P)` = Stata `elasticnet ..., alpha(0) lambda(P/(n−1))`；lasso 惩罚 P = scikit-learn `Lasso(alpha=P/(2n))` = Stata `lasso ..., lambda(P/(2·sqrt(n(n−1))))`。Stata 在命令内部用除以 n 的标准差标准化，这就是 n−1 与 sqrt(n(n−1)) 的来源。

- 超大情形（2059 个变量 > 1966 个样本）的最终 lasso 拟合：Stata（`tolerance(1e-10)`）样本内 RMSPE 36.714317、样本外 39.065664；StatsPAI 为 36.705352 / 39.065450（差 2.4e-4）。scikit-learn `Lasso` 在同一惩罚下、对偶间隙 1e-12 时与 StatsPAI 完全一致；lasso 的拟合值唯一，去掉 Stata 判为共线的 `sS_x_19` 也不改变结果。所以是 Stata 在 k > n 时没有收敛到最优，不是 StatsPAI 的问题，无需修复。


## 第 25 章：时间序列回归与预测

StatsPAI 1.47.0，Stata 18 MP。章节脚本：`books/dogan-econometrics-with-python/ch25_time_series.py`，
Stata 参照：`stata/ch25.do`。50 个比对项全部 ✅（AR/ADL、HC1 与 Newey–West、精确极大似然
ARIMA 及其预测区间、AIC/BIC 定阶、ADF、QLR、伪样本外预测、三组蒙特卡洛）。

**本章没有发现 StatsPAI 算错的数字。** 下面只有易用性问题。

### 一、易用性问题

#### 1. 滚动/递推重估与断点搜索时，每次拟合都触发“设定搜索”警告

伪样本外预测要对同一个模型在逐期扩大的样本上反复估计；QLR 检验要对每个候选断点各估计一次
（本章分别是 43 + 43 + 60 + 60 次和 144 + 112 次）。从第 20 次左右起，每次 `sp.regress` 都会发出：

```
AssumptionWarning: sp.regress: This is one of 20 distinct specifications of 'YGROWTH' fitted in
this session. Its p-value and confidence interval treat it as the only test; they do not account
for the search.
```

公式完全相同，只是样本窗口不同，这并不是设定搜索（p-hacking）。另外，“listwise deletion”提示
说“further notes of this kind for this data frame are not repeated”，但每个窗口切片都是新的
DataFrame，所以每次都会再提示一遍。

最小复现：

```python
import numpy as np, pandas as pd, statspai as sp
d = pd.DataFrame({"y": np.random.default_rng(0).normal(size=200)})
d["y1"] = d.y.shift(1)
for end in range(100, 200):
    sp.regress("y ~ y1", data=d.iloc[:end])   # 第 20 次左右起每次都警告
```

建议：同一公式、同一因变量、只是样本行不同（子样本、滚动、递推窗口）时，不计为不同设定；
或者提供一个关闭这类提示的开关（例如 `sp.options(spec_search_warning=False)`）。章节脚本目前用
`warnings.filterwarnings` 按消息文本过滤。

说明：`sp.rolling(formula, data, window, recursive=True)` 可以一次完成递推最小二乘，本章的伪样本外
预测已改用它，不会产生上述警告；但 QLR 的断点循环（需要逐个断点做 HC1/HAC 的 Wald F）仍然只能
逐次调用 `sp.regress`。`sp.structural_break(method="sup-f", vce="hc1")` 在本例的网格上得到与书中
完全相同的 sup F（6.3944，1980:Q4），但：(a) `vce` 只接受 `'nonrobust'/'hc0'/'hc1'`，第二个 QLR
（Newey–West 4 阶）做不了；(b) 只返回 sup F，不返回每个候选断点的 F（画书中图 25.18/25.19 需要整条
路径）；(c) 候选区间只能按 `min_segment` 比例截尾，不能像书中那样指定 1970:Q1–2005:Q4。
如果 `structural_break` 支持 `vce="hac", hac_lags=`、显式候选断点列表并返回 F 路径，这两个循环都可以省掉。

#### 2. `sp.rolling` 的 `window` 按完整观测计数（文档可以更明确）

`window` 是去掉缺失值之后的观测数。数据前两行因滞后项缺失时，`window=len(data.loc[:"2006Q4"])`
得到的第一个窗口结束于 2007:Q2，而不是 2006:Q4。这和 Stata `rolling, window()` 按时间跨度计数
不同。建议在文档里写明，或者提供 `first_end=`（第一个窗口的结束期）参数。

### 二、不是 StatsPAI 的问题

#### Stata `arima` 默认收敛标准过早停止（约 1e-4 相对误差）

AR(2)（1962:Q1–2017:Q3，223 期）：

| | 对数似然 | 常数 | ar.L1 |
|---|---|---|---|
| StatsPAI `sp.arima`（statespace） | -561.492360340465 | 2.9875761668 | 0.2772723930 |
| StatsPAI `sp.arima`（innovations_mle） | -561.492360340458 | 2.9875747385 | 0.2772723646 |
| Stata `arima y, ar(1/2)`（默认） | -561.492362055604 | 2.9879698147 | 0.2772971821 |
| Stata `arima y, ar(1/2) technique(nr) nrtolerance(1e-12) …` | -561.492360340459 | 2.9875747376 | 0.2772723722 |

Stata 默认结果的似然值更低，系数与 StatsPAI 相差约 1e-4。用严格的 Newton–Raphson 收敛后，Stata
与 StatsPAI 一致。注意 `technique(nr)` 会把标准误改成 OIM，需要同时写 `vce(opg)`。do 文件已对所有
`arima` 调用加上这些选项。

#### 书中代码的三处笔误（与 StatsPAI 无关，脚本按书中代码复现并给出更正值）

1. GDP 增长率的 AR(1)/AR(2) 写成 `.fit(vcov_type='HC1')`，statsmodels 忽略这个参数，所以书中表格
   实际是普通标准误。
2. ADL(4,4) 通胀模型的伪样本外预测把失业率第 j 阶滞后的系数乘到了第 j + 1 阶滞后上
   （书中 RMSFE 1.268，更正后 1.259）。
3. 断点之后的伪样本外预测一节，SER/FPE 用的是 1981:Q1–2017:Q4 全样本的拟合，而正文说是
   1981:Q1–2002:Q4；FPE 还用了 2 + 1 个参数而不是 4 + 1。


## 第 26–29 章：动态因果效应、VAR/协整/GARCH、回归理论

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新），对照 Stata 18 MP。
- 范围：第 26 章（动态因果效应，S&W 第 16 章）、第 27 章（VAR、协整、GARCH，S&W 第 17 章）、
  第 28 章（单回归元回归理论的模拟，S&W 第 18 章）。第 29 章与附录 C、D 没有计量计算（只有导入语句、
  作图与 NumPy 线性代数），未做。
- 结果：**46 项中 45 项一致**（相对误差 ≤ 1e-4），1 项 ⚠️（GARCH-t，见 B1）。脚本在
  `books/dogan-econometrics-with-python/ch26_*.py`、`ch27_*.py`、`ch28_*.py`。

### A. 算错的数值

本范围内**没有发现** StatsPAI 算错的数值。

### B. 运行报错 / 静默行为

1. **B1 `sp.garch(dist="t")` 收敛不充分**：优化在梯度范数约 2e-4 处停止（同一数据正态分布时为 1.6e-11）。
   估计值与 Stata（收紧收敛标准后）相差最多 3e-5，稳健标准误相差最多 1.3e-4，对数似然在 1e-8 内相同，
   所以不是找错了最大值，而是似然面平坦处停得早。

   ```python
   import numpy as np, statspai as sp
   from dg_data import read                      # books/dogan-econometrics-with-python
   w = read("WILL500IND.csv")
   r = (100 * w.value.pct_change()).dropna().to_numpy()
   g = sp.garch(r, p=1, q=1, vce="robust", dist="t")
   g.gradient_norm      # 1.95e-04
   g.params["omega"]    # 0.00661601
   g.params["nu"]       # 6.462625
   ```

   Stata：`arch ret, arch(1) garch(1) distribution(t) vce(robust) tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)`
   给出 omega = 0.00661619，nu = exp(lndfm2) + 2 = 6.462641，omega 的稳健标准误 0.00207155（StatsPAI 0.00207130）。
   推测：t 分布分支的停止准则（或 nu 方向的步长）比正态分支宽。建议对 t 分支用与正态分支相同的梯度容差，
   或在 `gradient_norm` 偏大时给出警告。

   另：Stata `arch` 的默认收敛标准本身停得偏早（正态 GARCH 估计值在第 5 位有效数字不同，ll 差 1e-7），
   这是 Stata 一方的问题，见 D。

### C. 缺功能（本书中用别的写法绕过）

1. **C1 没有多元 portmanteau 检验**（statsmodels `VARResults.test_whiteness`，即 Hosking/Lütkepohl
   `Q_h = T Σ_{j=1}^{h} tr(C_j' C_0^{-1} C_j C_0^{-1})`，χ²(K²(h − p))）。书中第 27 章用它检验 VAR(2) 残差。
   `VARResult` 只有 `lm_test`（Stata `varlmar`）。本书在脚本中用残差手算（Q = 7.795，与 statsmodels、
   Stata Mata 手算一致）。建议：`VARResult.portmanteau(lags, adjusted=False)`，带 Ljung-Box 式调整版本。

2. **C2 没有单变量 Jarque-Bera 检验**。书中对 GARCH 标准化残差做 `scipy.stats.jarque_bera`。
   `sp.sktest` 是 D'Agostino 检验（Stata `sktest`），不是 JB；`VARResult.normality_test` 只用于 VAR。
   `GARCHResult` 也没有残差正态性检验。本书用样本偏度、峰度手算 JB = n/6 (S² + (K − 3)²/4)。
   建议：`sp.jarque_bera(x)`，并让 `GARCHResult` 提供 `normality_test()`。

### 说明（不是问题，记录对应关系）

- statsmodels `cov_type='HAC', maxlags=m` = `sp.regress(..., robust="hac", hac_lags=m)`（无 N/(N−K)）；
  Stata 需 `newey, lag(m)` 后去掉 N/(N−K)。
- statsmodels `VAR.fit()` 的标准误 = `sp.var(..., se_df="r")` = Stata `var, dfk`。
- VAR 预测标准误：Stata `fcast compute` 包含参数不确定性，对应 `forecast(param_uncertainty=True)`；
  书中（statsmodels）不含，对应默认值。
- statsmodels `test_causality(kind='f')` 的分母自由度是 2 × (T − k) = 280，StatsPAI 与 Stata `vargranger`
  是 T − k = 140：F 统计量相同，p 值不同。

### D. Stata 一方的问题（不是 StatsPAI 的问题）

1. `arch` 默认收敛标准停得偏早：Wilshire 5000 收益率的 GARCH(1,1)（正态、稳健标准误）默认设置下
   ll = −9141.6208253558，收紧容差后 ll = −9141.6208252437，参数在第 5 位有效数字变化
   （alpha 0.0875309 → 0.0875279）。参照运行因此使用 `tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)`。
