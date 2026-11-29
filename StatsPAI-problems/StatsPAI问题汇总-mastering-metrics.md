# StatsPAI 问题汇总：Angrist & Pischke《Mastering 'Metrics》

本文件汇总用 StatsPAI 复现《Mastering 'Metrics》（2014）、并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。其他教材的问题见 [StatsPAI问题汇总-Wooldridge-Mixtape.md](StatsPAI问题汇总-Wooldridge-Mixtape.md)。

- **StatsPAI 版本**：1.46.6（PyPI）
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量、加权均值和计数。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28
- **代码与数据**：作者在 [masteringmetrics.com/resources](https://www.masteringmetrics.com/resources/) 公开的全部 Stata do 文件与数据（第 1、3、4、5、6 章）。第 2 章、表 1.5–1.6、表 3.1–3.2 的数据不公开，未纳入。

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

---

## A. 结果与 Stata 不一致

无。

---

## B. 性能

### B1. `sp.iv` 在大样本、带抽样权重和聚类、约 100 个虚拟变量时比 Stata 慢 3 倍左右 · 严重：中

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

---

## C. 易用性

### C1. `sp.sumstats(..., output="dataframe")` 返回的是格式化后的字符串，不是数字 · 严重：低

- **现象**：要的是加权均值和标准差的数值（表 1.1），但 `output="dataframe"` 返回的每个单元格都是保留两位小数的 `str`（如 `'3.77'`），无法参与计算或与 Stata 比对。最后改用 `sp.collapse(df, "(mean) ... (sd) ...", by="hi", weights="perweight")`，它返回双精度数，与 Stata `sum [aw=]` 完全一致。
- **另外**：`by="hi"`（是否有医疗保险）的两组被自动命名为 `Control` / `Treated`，这个变量并不是处理变量，标签会误导。
- **复现**：

```python
s = sp.sumstats(nhis, vars=["hlth"], by="hi", weights="perweight",
                stats=["mean", "sd"], output="dataframe")
type(s.iloc[0, 0])    # <class 'str'>；列名为 ('Control', 'Mean') ...
```

- **建议**：`output="dataframe"` 返回数值（格式化只用于 text/latex/html）；或增加 `output="raw"`。分组标签默认用变量的取值（`hi=0`、`hi=1`），只有用户声明是处理变量时才写 Control/Treated。

### C2. `sp.iv` 支持 `weights=` / `weights_as=`，但签名和 docstring 都没有写 · 严重：低

- **现象**：`sp.iv(..., weights="weight", weights_as="sampling", cluster="sob", small=False)` 能正确给出 Stata `ivregress 2sls ... [pw=weight], cluster(sob)` 的结果（表 6.3，系数和标准误一致到 1e-9），但 `sp.iv` 和 `statspai.regression.iv.iv` 的 docstring 里都没有 `weights` 一词，参数只经 `**kwargs` 传入。用户只能靠猜。
- **建议**：把 `weights` 和 `weights_as` 写进签名和 docstring，并说明与 Stata `[aw=]` / `[pw=]` 的对应关系（与 `sp.regress` 的写法保持一致）。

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
