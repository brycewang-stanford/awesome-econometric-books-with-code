# StatsPAI 问题汇总 — Ding《A First Course in Causal Inference》

书：Peng Ding, *A First Course in Causal Inference* (CRC, 2024)；书的 R 代码与数据在 Harvard Dataverse（doi:10.7910/DVN/ZX3VEV，版本 4.0）。
复现目录：[`books/ding-first-course-causal-inference`](../books/ding-first-course-causal-inference/)。
环境：StatsPAI 1.47.0（`.venv`），Stata 18 MP，R 4.x（只用来核对书的数字）。写之前查过 `~/Documents/GitHub/StatsPAI/CHANGELOG.md` 的 `[Unreleased]`，下列问题都不在里面。

总体：除 rdrobust 的两处 ⚠️（是 Stata 版 rdrobust 与 R 版的差别，见文末）外，所有结果与 Stata 一致。下面是复现过程中遇到的 StatsPAI 不便或缺口，没有一条导致数值错误。按严重程度排序。

---

## 处理结果（StatsPAI main，2026-12-05）

本报告的 5 条全部修复；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_matching.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修 | `sp.match(method="nnmatch")` 的 `model_info["matches"]` 是匹配集合的长表（unit、treated、match、weight、distance），与 Stata `teffects nnmatch, generate()` 一致，含同分的匹配集 |
| 2 | 已修 | 按 estimatr 2.0.0 的做法，`sp.difference_in_means(blocks=)` 把只有一个处理或对照单位的层合并处理。两种设计的估计、SE 和自由度都与 estimatr 一致到 1e-12。只有一个这样的层或一层占主导时仍拒绝，与 estimatr 相同 |
| 3 | 已修 | `sp.ipw` 的 `trim` 文档改为“截尾，不删除单位”，Crump 式删除指向 `sp.trimming` |
| 4 | 已修 | `sp.ipw` 和 `sp.aipw` 接受 `trim=(lower, upper)`。ipw ATE 0.918590026608、aipw 1.031948300436（SE 0.296860848608），与 R 的 `pmin` / `pmax` 写法一致到约 1e-9 |
| 5 | 已修 | `sp.evalue_rr` 接受单个靠近 1 的置信限，`evalue_rr(10.73, rr_lower=8.02)` 给出 15.5234。给的是远离 1 的那一侧时拒绝 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## 1.【功能缺口·中】`sp.match(method="nnmatch")` 不返回匹配集合（没有 `teffects nnmatch, generate()` 的等价物）

**现象**：书第 15、19 章要用 `Match()` 的 `index.treated` / `index.control`，对匹配对做差分回归（`lm(diff ~ diff.x)`）、匹配后平衡性检验（`lm(z ~ x, subset = c(index.treated, index.control))`）和 Rosenbaum 敏感性分析。`sp.match` 的结果里只有 `model_info["match_weights"]`（每个单位被用作匹配的次数 K_m），拿不到“哪个处理单位配了哪个（些）对照单位”。

**最小复现**：

```python
import statspai as sp
r = sp.match(cps, "re78", "treat", x_cps, method="nnmatch", estimand="ATT",
             metric="ivariance", bias_adjust=True)
r.model_info.keys()   # 没有匹配下标；只有 match_weights（K_m）
```

**Stata**：`teffects nnmatch (re78 x*) (treat), atet metric(ivariance) generate(nn)` 生成 `nn1 nn2 …`（含并列），本书 248 对（185 个处理单位，有并列）。

**结果**：只能在书的脚本里自己写一遍最近邻搜索（逆方差加权欧氏距离、保留并列）。自己写的 248 对与 Stata `generate()` 和 R `Match()` 完全一致，差分回归截距 1581.44 / 1842.06 三方一致。

**建议**：在 `model_info` 里加 `matches`（长表：treated_index, control_index, weight），或者给 `nnmatch` 加 `return_matches=True`。函数内部已有匹配下标（算 K_m 时用过），只是没有输出。

---

## 2.【易用性·低】`sp.difference_in_means(blocks=)` 遇到某层处理组或对照组少于 2 个单位时直接报错，拿不到点估计

**现象**：第 11 章按倾向得分分位数分 K = 80 层，有 3 层的处理组或对照组只有 1 个单位。Neyman 方差在这几层不可识别，R 的 `Neyman_SRE` 照样给出点估计（−0.2038），标准误为 NA。StatsPAI 抛出 `DataInsufficient`，点估计也拿不到。

```python
df["stratum"] = ps_strata(pscore, 80)
sp.difference_in_means(df, "y", "z", blocks="stratum")
# DataInsufficient: 3 blocks have fewer than two treated or two control units ...
```

**R**：`Neyman_SRE(z, y, ps.strata)` → `c(-0.2037700506, NA)`。

**处理**：脚本捕获异常，自己算加权分层均值差（与 Stata Mata 一致），K = 80 的标准误不比较。

**建议**：拒绝给方差是对的；但点估计仍然可识别，可以返回 `estimate` 并把 `se = NaN`，或者加 `on_singleton="nan"` 一类的选项。

---

## 3.【文档·低】`sp.ipw` / `sp.aipw` 的 `trim=` 是截尾（clip），文档却同时提到 Crump 等人的“删除”

**现象**：`sp.ipw(trim=0.1)` 把倾向得分截到 [0.1, 0.9]（winsorise，与书的 `pmax(0.1, pmin(0.9, e))` 一致，数值与 Stata Mata 完全相同）。但 docstring 写的是 “Trim propensity scores to [trim, 1 - trim]. … Crump et al. (2009) recommend dropping units with p outside [0.1, 0.9]”，读者容易以为会删掉样本。

**建议**：在 `trim` 说明里写明“截到边界，不删除单位”，并说明删除（Crump 法）需要先自行筛样本。

---

## 4.【易用性·低】`trim=` 只能对称截尾；单边截尾要绕道 `propensity=`

**现象**：第 13 章（ATT）只把倾向得分从上方截到 0.9（`pmin(0.9, e)`）。`sp.ipw` / `sp.aipw` 的 `trim` 只接受对称的 [t, 1−t]，`truncate=` 是按权重分位数截。只能先算好截尾后的倾向得分列，再用 `propensity="e_t"` 传入；这样做数值与书和 Stata 完全一致。

**建议**：让 `trim` 也接受 `(lower, upper)` 二元组。

---

## 5.【易用性·低】`sp.evalue_rr(rr, rr_lower)` 只给下限会报错

```python
sp.evalue_rr(10.73, 8.02)
# MethodIncompatibility: evalue_rr: provide BOTH rr_lower and rr_upper, or neither.
```

书（第 17 章）只用到点估计和离 1 较近的那个置信限。E 值本来只取决于较近的那个限，要求同时给出上下限没有必要。改用 `sp.evalue(rr, ci=(lo, hi), measure="RR")` 即可，结果与 Stata 一致。

**建议**：允许只给离 1 较近的那个限。

---

## 不是 StatsPAI 的问题（记录备查）

- **rdrobust 版本差异（2 处 ⚠️）**：Lee (2008) 数据上，`sp.rdrobust(house, "y", "x")` 与 R `rdrobust` 4.0.0（书用的）相差不到 1e-10（h = 0.135626，估计 0.063725）；Stata `rdrobust` 11.1.1 选出的带宽是 h = 0.135299，估计 0.063660。把 h、b 固定成 R 的值以后，两者点估计一致，但最近邻标准误仍差 0.2%（Stata 0.010935，R/StatsPAI 0.010958）。running variable 有质点（mass points），差异来自 Stata 版 rdrobust 的实现。意大利数据的模糊 RD 也一样：Stata h = 0.280790，R/StatsPAI h = 0.280772。StatsPAI 跟的是 R 版，没有问题。
- **书的 R 代码第 18 章有符号错误**：`OS_est_sa` 把增广项 `mean((z - pscore) * aug)` 加到 HT 估计上，正确的做法是减去。结果是 ε1 = ε0 = 1 时得到 −3.01，而不是第 12 章的 DR 估计 −0.019。脚本里两种网格都算了，都与 Stata 一致。
- **Stata `teffects aipw` 没有 `atet` 选项**：第 13 章 ATT 的 DR 估计在 Stata 一侧用 Mata 计算。
- **`sp.match` 的标准误与 R `Match()` 不同是定义不同**：`Match()` 默认用同方差的 Abadie–Imbens 方差，`sp.match(vce="iid")` 与它完全一致（876.42 / 916.59）；默认的 `vce="robust"` 与 Stata `teffects nnmatch` 一致。
- **弱工具变量模拟里 τ̂_D = 0**：第 21 章 π_c = 0.1 的设计中，2000 个样本里有 4 个第一阶段恰好为 0，Wald 估计为无穷。两边都只汇总有限值，数值一致。
