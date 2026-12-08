# StatsPAI 问题汇总 — Imbens 与 Rubin《Causal Inference for Statistics, Social, and Biomedical Sciences》（2015）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 与主分支（`fc0722aeb`）：D1 已在主分支修复
  （`sp.bal_tab(binary="std_sample")`），其余各条没有出现在里面。
- 范围：作者没有公开代码和大部分数据。移植覆盖开放数据能支持的部分：NSW 实验（第 5–8 章）、
  Project STAR（第 9 章）、Electric Company 配对实验（第 10 章）、Lalonde NSW + CPS/PSID 观察研究
  （第 13–21 章）、流感疫苗鼓励实验（第 23–25 章）。脚本在
  [`books/imbens-rubin-causal-inference/`](../books/imbens-rubin-causal-inference/)，逐例报告见
  [`parity/PARITY.md`](../books/imbens-rubin-causal-inference/parity/PARITY.md)（39 ✅ · 1 ⚠️ · 0 ❌ · 5 🎲）。
- 复现数据：`ir_data.py`：Kentaro Matsuura 复现仓库中第 8、9、10、25 章的 CSV（固定提交 `98b8b3b`），
  以及 Rajeev Dehejia 主页上的 NSW 实验样本和 CPS、PSID 对照组。
- 没有发现算错的数值：所有可在 Stata 中计算的结果都一致（Monte Carlo 结果在 3 个 MC 标准误以内）。
  下面是约定差异和缺少的功能。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| D1 | `sp.bal_tab(binary="std")` 用总体方差 `p(1−p)` 标准化二元协变量，书中（Imbens–Rubin 的 normalized difference）用样本方差 `s²`；处理组只有 185 人时差约 0.2%（主分支已新增 `binary="std_sample"`） | 约定差异 | 14 |
| C1 | 没有随机化实验的基于模型（贝叶斯）的缺失潜在结果插补：书中第 8–10 章的 `tau_fs` 后验（Matsuura 的 Stan 模型 1–4、分层与配对模型）都算不了 | 缺功能 | 8, 9, 10 |
| C2 | 没有贝叶斯主分层模型（两侧不依从、协变量进入分层概率、放宽排他性约束）：第 25 章的 `tau_late` 后验算不了；`sp.principal_strat` 是 SACE / Zhang–Rubin 界那一类频率派方法 | 缺功能 | 25 |
| C3 | 没有 Imbens–Rubin 的倾向得分设定选择算法（基本协变量 + 逐步加入一次项（LR > `C_lin` = 1）+ 逐步加入二次项（LR > `C_qua` = 2.71）），只能用 `sp.logit` 自己写循环 | 缺功能 | 13 |
| C4 | 没有 Imbens–Rubin 的按倾向得分分层规则（在线性化得分的 t 统计量 > 1.96 且两半都有足够处理组、对照组单位时在中位数处分裂）；`sp.pscore` 用 Becker–Ichino 规则 | 缺功能 | 17 |
| E1 | `sp.trimming(method="crump")` 只返回修剪后的数据，不返回最优阈值 α（以及对应的 γ）；书中第 16 章要报告 α | 不便 | 16 |
| E2 | `sp.principal_strat` 用在不依从（treat = 分配 Z，strata = 接受 W）时，分层比例的键名是 `"always-taker / always-survivor"`、`"never-taker / never-survivor"`，并会跑 bootstrap 和 Zhang–Rubin 界；只想要依从类型比例时没有更轻的入口 | 不便 | 24 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：3 条已修，1 条已补文档，1 条此前已修，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_matching_b.py` 和 `tests/test_book_dec08_expt.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| D1 | 此前已修 | 主分支 `sp.bal_tab` 新增 `binary="std_sample"`，用样本方差标准化，得 2.427747（`"std"` 为 2.432122） |
| C1 | 未做 | 新功能（随机化实验的贝叶斯潜在结果插补），留待后续一轮 |
| C2 | 未做 | 新功能（贝叶斯主分层模型），留待后续一轮 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.ps_select`，实现 Imbens–Rubin 的逐步设定算法（一次项 LR > `C_lin`、二次项 LR > `C_qua`）。与 Stata 18 循环一致：11 个 LR 统计量，loglik −210.227803021253，系数相对差 1e-6 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.ps_blocks`，实现 Imbens–Rubin 的分层规则。与 Stata 18 一致：各层计数完全相同，score_min 差 1e-6 以内（相对，来自 logit 的收敛容差） |
| E1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.trimming()` 在返回数据的 `.attrs` 里记下 alpha、gamma、method、n_kept、n_dropped。nsw_dw 上 delta 0.0755585566490443（保留 350 行，处理组 158），与 R PSweight 一致 |
| E2 | 已补文档（StatsPAI 495cad4e2，未发布） | `sp.principal_strat` 的 docstring 加了 Notes，说明 `n_boot=0` 只给点估计，以及两套份额标签在不依从情形下的含义；`n_boot=0` 时不再发 3 条多余的 bootstrap 警告。键名没有改，要走弃用流程，留给负责人决定。负责人决定（2026-12-08）：键名不改 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## C. 缺功能

1. **C1 基于模型的插补。** 书中第 8 章对 NSW 实验用四个正态模型插补缺失的潜在结果，读出有限样本
   平均效应 `tau_fs` 的后验分布（Matsuura：模型 1 为 1.79 (0.63)，模型 3 为 1.57 (0.50)）；第 9 章 STAR
   分层模型 0.224 (0.069)，第 10 章配对模型 8.47 (1.68)。StatsPAI 的 `sp.bayes_regress` 只能拟合其中的回归部分，
   没有"按处理组分别建模 → 抽取缺失潜在结果 → 计算 `tau_fs`、分位数处理效应"这一流程。本仓库只核对了确定性的
   部分：模型 3 两组各自的 OLS 和由它们得到的插补估计 1.5695（Stata 一致），与 Matsuura 的后验均值 1.57 很接近。
   建议：`sp.bayes_impute_po(data, y, treat, covariates=None, model="normal"|"two_part", rho=..., blocks=..., pairs=...)`，
   返回 `tau_fs`、`tau_quant_*` 的后验抽样。

2. **C2 贝叶斯主分层。** 第 25 章（Matsuura `chap25/model/model.stan`，150 行）：三个依从类型的多项 logit 概率
   依赖协变量，各类型内结果为 logit，never-taker 的排他性约束被放宽。结果：`tau_late` −0.15
   (−0.36, 0.00)。本仓库只核对了矩估计：ITT_W、ITT_Y、2SLS LATE（−0.2617）和依从类型比例。

3. **C3 倾向得分设定选择。** 书中第 13 章的算法在本仓库用 `sp.logit` 循环实现（`ch13_21_observational.py`），
   Stata 同样循环；选出的项和最终 logit 完全一致。建议做成 `sp.ps_select(data, treat, basic=[...],
   candidates=[...], c_lin=1, c_qua=2.71)`，返回所选项、每步的 LR 统计量和最终模型。

4. **C4 Imbens–Rubin 分层规则。** 本仓库用 NumPy 实现（t_max = 1.96，每半至少 3 个处理组、3 个对照组和
   K + 2 个单位），再用 `sp.difference_in_means(blocks=)` 估计；块写入数据缓存，Stata 读同样的块核对估计。
   建议给 `sp.pscore` 加 `rule="imbens_rubin"`，或新增 `sp.ps_blocks(...)`。

## D. 约定差异

1. **D1 二元协变量的标准化差异。**
   ```python
   import statspai as sp
   from irfit import lalonde
   d = lalonde("cps")
   sp.bal_tab(d, "treat", ["black"], binary="std", s_d_denom="pooled").table.loc["black", "diff_un"]
   # 2.432122   （分母 sqrt((p1(1-p1) + p0(1-p0)) / 2)）
   ```
   Stata（书中公式，样本方差）：
   ```stata
   summarize black if treat == 1   // mean .8432432, Var r(Var)
   summarize black if treat == 0
   * (m1 - m0) / sqrt((v1 + v0) / 2) = 2.427747
   ```
   相对差 0.18%。连续协变量和线性化倾向得分完全一致。cobalt 的约定就是 `p(1−p)`，所以不算错；
   但书中的 normalized difference 是样本方差。主分支已新增 `binary="std_sample"`，发布后本例改用它即可变为 ✅。

## E. 不便

1. **E1 `sp.trimming` 不返回 α。** 现在只能从修剪后的样本读出 `ps` 的最小值和最大值；建议在返回的
   DataFrame 的 `attrs` 中放 `alpha`、`gamma`，或提供 `sp.crump_alpha(ps)`。
2. **E2 依从类型比例。** 见上表。

## 与 Stata 对齐时需要注意的选项（不是错误）

- `sp.ivreg(robust="hc1")` 带 `N/(N−K)` 因子；Stata `ivregress 2sls, vce(robust)` 不带，要用 `robust="hc0"`
  （本书 LATE 的标准误差 5e-4 和 1.3e-3 就是这个因子）。
- `sp.aipw` 默认的 `se_method="influence"`（有效影响函数方差）不计入两个 nuisance 模型的估计误差，
  与 `teffects aipw` 差 2.6%（Lalonde 修剪样本，ATE 标准误）；`se_method="sandwich"` 与 Stata 一致到 1e-14。
  这是文档写明的选择，不算错，但从 Stata 迁移的用户容易踩到：可以考虑在 `cross_fit=False` 时默认用 sandwich，或在
  summary 里注明方差类型。

## 不是 StatsPAI 的问题

- 书中的表号和书中印出的数字无法核对：作者没有公开代码，书中使用的 NSW 摘录、蜂蜜止咳、教师激励、
  巴比妥类药物、彩票数据都没有公开。本仓库的例题编号是按章节自定的，用的是公开的 Dehejia 版本数据；
  书中印出的数值可能因样本细节不同而不同。
- Matsuura 的 Stan 后验摘要是 MCMC 结果（种子 123，4 条链），只能作为参考，不能逐位复现。
