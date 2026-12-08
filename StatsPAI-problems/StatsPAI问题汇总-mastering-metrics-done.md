# StatsPAI 问题汇总：Angrist & Pischke《Mastering 'Metrics》

本文件汇总用 StatsPAI 复现《Mastering 'Metrics》（2014）、并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。其他教材的问题见 [StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md](StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md)、[StatsPAI问题汇总-causal-inference-mixtape-done.md](StatsPAI问题汇总-causal-inference-mixtape-done.md)。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量、加权均值和计数。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28
- **代码与数据**：作者在 [masteringmetrics.com/resources](https://www.masteringmetrics.com/resources/) 公开的全部 Stata do 文件与数据（第 1、3、4、5、6 章）。第 2 章、表 1.5–1.6、表 3.1–3.2 的数据不公开，未纳入。

## 1.47.0 复测结果

仍存在 3、已修 0、部分修复 0、撤销 1、未复测 0（C1 含两个独立问题，拆成 C1a、C1b 计）。另有 1 个复测时新发现的问题（A1，**算错数且不报错**，不计入上面的数）。D 节是 Stata、书中代码或本仓库 do 文件的问题，没有复测。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| A1（新） | `sp.iv`/`sp.ivreg` 静默丢掉竖线后的固定效应 | 仍存在（1.46.6 也有） | 系数 0.969884，与不加固定效应完全相同；`absorb=` 给 0.998429 |
| B1 | 大样本、加权、聚类、约 100 个虚拟变量时很慢 | 仍存在 | 2SLS 38 秒（1.46.6 33 秒，Stata 同日 7.7–8.5 秒）；加州趋势 61 秒（1.46.6 57 秒，Stata 13.3 秒） |
| C2 | `sp.iv` 的 `weights=`/`weights_as=` 没写进签名和 docstring | 仍存在 | 签名只有 `**kwargs`，`sp.iv` 的 docstring 中没有说明权重参数 |
| C1b | `sumstats(by=)` 把普通分组变量标成 Control/Treated | 仍存在 | 列名 `('Control', 'Mean')`、`('Treated', 'Mean')` |
| C1a | `sumstats` 拿不到数值，只有格式化字符串 | 撤销 | `output="numeric"` 返回 float64（3.716696、1.025584），1.46.6 已有 |

---

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.iv("y ~ (x ~ z) \| s")` 不再静默丢掉竖线后的部分，报 `MethodIncompatibility` 并提示用 `absorb=`（已在 main 上，见 CHANGELOG 的 "`\| ...` blocks are no longer ignored"） |
| B1 | 部分改善 | 投影改用带校验的正规方程（条件不好时退回最小二乘），共线检查只扫 QR 的 R 因子，聚类求和改成稀疏乘积。表 6.3 的两个模型在四分之一样本上从 40.8 秒降到 18.2 秒、65.0 秒降到 27.4 秒（同一台高负载机器上前后对比），估计值和全部诊断量逐位不变。全样本、空闲机器上与 Stata 的倍数没有重测，预计仍慢于 Stata。带权重的 `absorb=` 仍未实现 |
| C2 | 已修 | `sp.iv` 的签名和 docstring 写出 `weights=`、`weights_as=`，`sp.describe_function("iv")` 列出 `weights` |
| C1b | 已修 | `sumstats(by=)` 只在分组变量名像处理变量（`treat`、`treated`、`treatment`、`d`、`trt`）时写 Control/Treated，其余按取值写 `0`/`1`。⚠️ 列名会变，MIGRATION.md 有说明 |
| C1a | 无需处理 | 已撤销 |

## 总体结果

| 章 | 内容 | 与 Stata 一致 |
|---|---|---|
| 1 | 表 1.1 NHIS；表 1.3、1.4 RAND 健康保险实验（家庭聚类） | **130 / 130** |
| 3 | 表 3.3 明尼阿波利斯家暴实验 | **26 / 26** |
| 4 | 图 4.2、4.4、4.5，表 4.1 最低饮酒年龄 RD | **36 / 36** |
| 5 | 图 5.1–5.3 银行倒闭；表 5.2–5.3 DD（州趋势、人口加权） | **87 / 87** |
| 6 | 表 6.2 双胞胎；表 6.3 童工法 IV（抽样权重 + 州聚类）；表 6.4–6.5 出生季度 IV；图 6.1–6.4 | **146 / 148**，另 2 项 ⚠️ 是 Stata 的问题（D1） |
| **合计** | | **425 / 427 ✅ · 2 ⚠️ · 0 ❌** |

**没有发现 StatsPAI 算错的数字。** 第 6 章唯一的两处 ⚠️（表 6.3 带州趋势的 2SLS，相对误差 3e-4）经核查是 **Stata `ivregress` 的数值精度问题**，StatsPAI 的结果是对的，见 D1。下面 B、C 两节是性能和易用性问题。

1.47.0 实测：上面的结论只针对书中例子。复测时在书外发现 `sp.iv` 静默丢掉固定效应的问题，见 A1。

---

## A. 结果与 Stata 不一致

书中例子没有。以下是 1.47.0 复测时新发现的问题（排查 B1 建议里的 `absorb=` 时遇到）。

### A1. `sp.iv`/`sp.ivreg` 静默丢掉 `(内生 ~ 工具)` 公式中竖线后面的部分 · 严重：高 〔1.47.0：仍存在；1.46.6 也有〕

- **现象**：用户按 fixest/`sp.feols` 的习惯写 `y ~ (x ~ z) | s`，想吸收固定效应 `s`。`sp.iv` 和 `sp.ivreg` 照常返回结果，没有任何警告，但 `| s` 被整个丢掉，结果等于不加固定效应的 2SLS。竖线后面写一个不存在的列名也不报错。
- **复现**：

```python
import numpy as np, pandas as pd, statspai as sp
rng = np.random.default_rng(0); n = 3000
d = pd.DataFrame({"s": rng.integers(0, 20, n), "z": rng.normal(size=n)})
d["x"] = d.z + 0.3 * d.s + rng.normal(size=n)
d["y"] = d.x + 0.5 * d.s + rng.normal(size=n)
sp.iv("y ~ (x ~ z) | s", data=d).params["x"]              # 0.969884（SE 0.058153）
sp.iv("y ~ (x ~ z)", data=d).params["x"]                  # 0.969884，同上
sp.iv("y ~ (x ~ z)", data=d, absorb="s").params["x"]      # 0.998429（SE 0.018141），正确
sp.iv("y ~ (x ~ z) | no_such_column", data=d).params["x"] # 0.969884，不报错
```

- **范围**：有外生控制变量（`y ~ c + (x ~ z) | s`）、带 `weights=` 和 `cluster=` 时、以及 `method="liml"/"fuller"/"gmm"/"jive"` 时同样丢掉。`sp.liml` 报 `KeyError: ['| s']`（会报错，但信息难懂）；`sp.regress("y ~ x | s")` 有清楚的 `MethodIncompatibility`。
- **原因**：`regression/iv.py` 的 `_two_part_to_block_formula()` 见到带括号的 IV 块就原样返回（注释写 "Any other use of `|` is left for the parser to judge"），`_materialise_formula_terms()` 见到 `|` 也原样返回，后面的解析器忽略了竖线后的内容。docstring 写明 "Fixed effects go in ``absorb=``, not after a bar"，但没有强制执行。
- **建议**：报 `MethodIncompatibility` 并提示改用 `absorb=`；或者把竖线后的项当作 `absorb=` 处理。

---

## B. 性能

### B1. `sp.iv` 在大样本、带抽样权重和聚类、约 100 个虚拟变量时比 Stata 慢 3 倍左右 · 严重：中 〔1.47.0：仍存在〕

- **现象**：表 6.3（Acemoglu–Angrist 2000，722,343 个观测，`C(year) + C(yob) + C(sob)` 约 100 列虚拟变量，`[pw=weight]`，按 48 个出生州聚类）。耗时如下表。第 6 章整章 StatsPAI 运行约 10.5 分钟，Stata 约 2.3 分钟（不含后加的 FWL 核对）。CI 每次推送都要重跑整章。

| 模型 | StatsPAI 1.46.6 | Stata 18 MP |
|---|---:|---:|
| `sp.regress`（OLS，无州趋势） | 19.4 秒 | 9.1 秒 |
| `sp.iv`（2SLS，无州趋势） | 146.0 秒 | 47.2 秒 |
| `sp.iv`（2SLS，加 `C(sob):yob` 州趋势） | 270.1 秒 | 86.3 秒 |

  计时时 StatsPAI 和 Stata 在同一台机器上部分时间同时运行，绝对秒数只作参考；倍数（约 2–3 倍）是可信的。

- **复现**：

```python
import statspai as sp, time
from mm_data import read_data          # books/mastering-metrics/mm_data.py
aa = read_data("AA_small.dta")
t = time.time()
iv = sp.iv("lnwkwage ~ C(year) + C(yob) + C(sob) + (indEduc ~ cl7 + cl8 + cl9)", data=aa,
           weights="weight", weights_as="sampling", cluster="sob", small=False)
print(iv.params["indEduc"], time.time() - t)   # 0.124257，约 146 秒
```

- **建议**：先查耗时在哪一步（构造 patsy 设计矩阵、共线性检查、还是聚类 meat 的逐组循环）。2SLS 只需对 `[X, Z]` 做一次 QR，再按组累加 `Z'u`；虚拟变量多时也可以先 FWL 吸收。按 docstring，`small=False` 的大样本统计量不适用于 `absorb=`，所以这里没法用 `absorb=` 提速；若能支持，这类模型会快得多。

1.47.0 实测：问题仍在，倍数比原来写的大。上面的复现代码可直接运行。2026-11-29 两个版本前后脚计时（负载约 4–5），Stata 同日重新计时两次（取两次的范围）：

| 模型（722,343 个观测） | 1.47.0 | 1.46.6（同时段） | Stata 18 MP（同日） | 1.47.0 / Stata |
|---|---:|---:|---:|---:|
| `sp.regress`（OLS，无州趋势） | 4.4 秒 | 3.9 秒 | 1.4–1.5 秒 | 约 3 倍 |
| `sp.iv`（2SLS，无州趋势） | 38.0 秒 | 33.3 秒 | 7.7–8.5 秒 | 约 4.5–5 倍 |
| `sp.iv`（2SLS，加州趋势） | 61.4 秒 | 56.6 秒 | 13.3–13.5 秒 | 约 4.5 倍 |

估计值两个版本相同（0.124257、0.399353）。今天的绝对秒数（两边都是）比上面原表小 4–6 倍，原表应是在两个程序同时运行时测的，秒数偏大；以本表为准。两个版本的差别在负载波动范围内。

另外，上面的建议需要补充：`sp.iv(..., absorb=, weights=)` 目前直接报 `MethodIncompatibility: weighted fixed-effect absorption is not implemented on the IV path`（1.46.6 相同），所以本表的模型带权重，无论如何都用不上 `absorb=`。不要用 `y ~ (x ~ z) | s` 代替，见 A1。

---

## C. 易用性

### C1. `sp.sumstats(..., output="dataframe")` 返回的是格式化后的字符串，不是数字 · 严重：低 〔1.47.0：C1a 撤销（字符串部分）；C1b 仍存在（分组标签）〕

- **现象**：要的是加权均值和标准差的数值（表 1.1），但 `output="dataframe"` 返回的每个单元格都是保留两位小数的 `str`（如 `'3.77'`），无法参与计算或与 Stata 比对。最后改用 `sp.collapse(df, "(mean) ... (sd) ...", by="hi", weights="perweight")`，它返回双精度数，与 Stata `sum [aw=]` 完全一致。
- **另外**：`by="hi"`（是否有医疗保险）的两组被自动命名为 `Control` / `Treated`，这个变量并不是处理变量，标签会误导。
- **复现**：

```python
s = sp.sumstats(nhis, vars=["hlth"], by="hi", weights="perweight",
                stats=["mean", "sd"], output="dataframe")
type(s.iloc[0, 0])    # <class 'str'>；列名为 ('Control', 'Mean') ...
```

- **建议**：`output="dataframe"` 返回数值（格式化只用于 text/latex/html）；或增加 `output="raw"`。分组标签默认用变量的取值（`hi=0`、`hi=1`），只有用户声明是处理变量时才写 Control/Treated。

1.47.0 实测：
- C1a（撤销原结论）：`output="dataframe"` 按设计返回显示用的字符串，docstring 写明了；要数值用 `output="numeric"`，它支持 `by=` 和 `weights=`，返回 float64（`hi=0` 组均值 3.716696、标准差 1.025584，与 `sp.collapse` 一致）。1.46.6 已有这个选项，所以建议里的 `output="raw"` 不需要。
- C1b（仍存在）：`by="hi"` 的两组仍叫 `Control`/`Treated`，`output="numeric"` 也一样。

### C2. `sp.iv` 支持 `weights=` / `weights_as=`，但签名和 docstring 都没有写 · 严重：低 〔1.47.0：仍存在〕

- **现象**：`sp.iv(..., weights="weight", weights_as="sampling", cluster="sob", small=False)` 能正确给出 Stata `ivregress 2sls ... [pw=weight], cluster(sob)` 的结果（表 6.3，系数和标准误一致到 1e-9），但 `sp.iv` 和 `statspai.regression.iv.iv` 的 docstring 里都没有 `weights` 一词，参数只经 `**kwargs` 传入。用户只能靠猜。
- **建议**：把 `weights` 和 `weights_as` 写进签名和 docstring，并说明与 Stata `[aw=]` / `[pw=]` 的对应关系（与 `sp.regress` 的写法保持一致）。

1.47.0 实测：`sp.iv` 的签名是 `(formula, data, *, method, augmented_diagnostics, missing, **kwargs)`，`statspai.regression.iv.iv` 的签名也没有 `weights`；docstring 里出现的 "weight" 只指 GMM 权重矩阵。`sp.describe_function("iv")` 的参数列表里有 `weights_as`，却没有 `weights`。

---

## D. 不是 StatsPAI 的问题（记录在此，供参考）

### D1. 表 6.3 带州趋势的 2SLS：Stata `ivregress` 损失约 4 位精度，StatsPAI 是对的

- **现象**：`ivregress 2sls lnwkwage (indEduc = cl7 cl8 cl9) i.year i.yob i.sob i.sob#c.yob [pw=weight], cluster(sob)` 报告 **0.399472**（SE 0.360590）。StatsPAI 给出 **0.399353**（SE 0.360385），相对差 3e-4，比对结果为 ⚠️。
- **原因**：出生年份 `yob` 取 1900–1949，与 48 个出生州虚拟变量相乘，设计矩阵条件数很差。核查结果：
  - Stata 用 `regress` 分两步做 2SLS，得 0.399353，`yob` 中心化与否结果相同；
  - 把 `yob` 中心化后再跑 `ivregress`，Stata 把 `cl7`–`cl9` 判为共线并拒绝估计（r(481)）；
  - 先用 FWL 把控制变量偏掉，再跑 `ivregress ... , noconstant`（数值上良态，大样本聚类方差相同），Stata 得 **0.399353008**、SE **0.360384880**；
  - StatsPAI 得 0.399353008、SE 0.360384897，`yob` 中心化前后都一样，与 FWL 结果一致到 1e-8。
- **处理**：`stata/ch06.do` 同时导出 FWL 结果（`ex6_3_iv2_fwl`），StatsPAI 与之 ✅；原始 `ivregress` 的 ⚠️ 保留，并在 `PARITY_NOTES` 中说明。这一例可以作为 StatsPAI 数值稳定性的正面例子。

### D2. 书中代码的两个小陷阱

- 表 5.3 的 do 文件写的是 `beertax`，数据里的变量是 `beertaxa`；Stata 接受无歧义的变量名缩写，所以能跑。StatsPAI 的公式必须写全名，写错时报 `ColumnNotFound`，没有静默出错。
- 表 1.4 的 CPI 调整用 `gen` 生成，Stata 默认存成单精度 float；Python 端用 `.astype("float32")` 复现，结果一致。

### D3. 数据来源

- 表 6.2 的双胞胎数据 `pubtwins.dta` 放在 Princeton DataSpace，下载需要通过浏览器验证，脚本无法直接获取。改用 `masteringmetrics` R 包（github.com/jrnold/masteringmetrics）中同一份数据，用 `pyreadr` 读入并写成 `pubtwins.dta`，Stata 也读这份文件。结果与书中表 6.2 一致（OLS 0.110、组内差分 0.062、IV 0.116、组内差分 IV 0.108）。
- `mm_data.py` 逐表下载出版社的各章 zip（不下载 37.7 MB 的总包），只取需要的文件。

### D4. 本仓库 Mixtape 版 do 文件里的辅助程序 `endog_last` 有潜在问题

- `books/causal-inference-mixtape/stata/ch07.do` 中的 `endog_last` 在没有外生回归元时，Mata 的 `(n+1)..(k-1)` 会倒着数，把内生变量导出两次。Mixtape 的模型都带外生变量，没有触发；本书第 6 章的 `ivregress 2sls lnw (s = q4)` 触发了，已在 `books/mastering-metrics/stata/ch06.do` 中修正。与 StatsPAI 无关，记录在此以免以后复用时出错。
