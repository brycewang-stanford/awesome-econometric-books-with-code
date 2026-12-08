# StatsPAI 问题汇总 — Train《Discrete Choice Methods with Simulation》（第 2 版，2009）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP
  （`clogit`、`nlogit`、`cmmprobit`，SSC `mixlogit`）。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面（那里与本书相关的只有
  `sp.mprobit` 独立误差且五个以上备选项的修复，本书只有四个备选项）。也查了 StatsPAI 主分支源码
  （`99e7c11bf`）：`sp.mixlogit` 的分布仍只有 normal / lognormal / triangular，`sp.mprobit` 仍没有
  新数据预测，`clogit` 结果的 `predict(what="mean")` 仍返回线性指数。
- 范围：Train 与 Croissant 在 R 包 mlogit 中写的四个习题（`e1.mlogit.R`–`e4.mprobit.R`，对应第 3、4、5、6 章）
  和 Train 本人的 Matlab 程序 `mxlmsl`（第 10 章，最大模拟似然的混合 logit）。脚本在
  [`books/train-discrete-choice/`](../books/train-discrete-choice/)，逐例报告见
  [`parity/PARITY.md`](../books/train-discrete-choice/parity/PARITY.md)。
- 复现数据：`read(...)` 来自 `books/train-discrete-choice/dcm_data.py`（Train 主页的 `data.txt` 和
  CRAN 镜像上 mlogit 2.0-0 的 `Heating`、`HC`、`Electricity`、`Mode`）。

结论：条件 logit、嵌套 logit、混合 logit（`sp.mixlogit` 用 Stata `mixlogit` 的 Halton 抽样）都与 Stata
一致到 1e-6 以内；多项 probit 的差异来自 Stata 的模拟误差和不收敛，不是 StatsPAI 的问题。问题集中在
**预测**（`clogit` 的 `predict` 默认值、`mprobit` 没有新数据预测）和**缺少的分布 / 检验**。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.clogit` 结果的 `predict(data)`（默认 `what="mean"`）返回线性指数 `xb`，不是选择概率；与 `what="link"` 完全相同，没有任何提示 | 静默返回错误含义的数值 | 3 |
| B1 | `sp.clogit` 结果的 `predict()` 不给 `data` 时报 `NotImplementedError: In-sample fitted values not stored`，而样本内概率其实就在 `predicted_probs` 里 | 不便 / 报错误导 | 3 |
| B2 | `sp.mixlogit` 把随机系数的标准差固定为正（`|σ|`）。固定一组 Halton 抽样时 `b + s z` 与 `b − s z` 是两个不同的模拟似然，StatsPAI 只搜索正号一支；本书车辆数据上这一支恰好更高（−1306.3639，Stata 默认起点停在 −1306.6117），但没有文档说明，也不能选另一支 | 约定，未说明 | 10 |
| C1 | `sp.mixlogit` 没有均匀分布（以及 Train 程序里的截断正态、S_B、零均值正态误差成分）：习题 3 的 `Elec.mxl3`–`Elec.mxl5` 无法估计 | 缺功能 | 6 |
| C2 | `sp.mprobit` 没有对新数据的预测，也不能在给定参数处求值（Stata `predict` / `from(..., copy) iterate(0)`）：习题 4(d)「汽车成本翻倍后的份额」做不了 | 缺功能 | 5 |
| C3 | 没有分层贝叶斯混合 logit（Train 第 12 章 `mxlhb.m`；R `bayesm::rhierMnlRwMixture`） | 缺功能 | 12 |
| C4 | 没有 `clogit` / `mixlogit` 之后的得分（LM）检验（R `mlogit::scoretest`）：习题 1(f) 和 3 的 score test | 缺功能 | 3, 6 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：2 条已修，2 条部分修复，1 条已补文档，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ldv.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。clogit 结果有了自己的 `predict`，默认是 Stata 的 `pc1`（组内选择概率），`what="link"` / `"xb"` 才是线性指数。Train 的 Heating 数据前几行 0.0955、0.0509、0.4642；与 Stata `predict pc1` 在第 1/4/5/120 行一致（.263898243962 等） |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `predict()` 不给数据时返回样本内概率，也支持新数据和 `alt=` 布局；`data_info["fitted_values"]` 已设置。全为 0 或全为 1 而被剔除的组，`predicted_probs` 从 0 改为 pc1（Stata .26389824） |
| B2 | 已补文档（StatsPAI 495cad4e2，未发布） | `sp.mixlogit` 的 docstring 加了 Notes：搜索只覆盖标准差为正的一支（m + \|s\|z），Halton 抽样不对称，所以正负两支是不同的模拟似然，与 Stata 的差属模拟误差。没有加 `start=` |
| C1 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `random_dist="uniform"`，即 m + s(2u − 1)（R mlogit 的 `"u"`，s 为半宽）。二元选择例子有闭式似然，估计离精确最大值 0.03 以内，精确对数似然差 1e-3 以内。截断正态、S_B 和零均值误差成分是新功能，留待后续 |
| C2 | 部分修复（StatsPAI 495cad4e2，未发布） | mprobit 结果新增 `predict(data=None, what="pr", newdata=None, params=None)`，可对新数据预测，也可在给定参数处求值。与 Stata `mprobit m x1 x2, baseoutcome(1) intpoints(30)` 在 x1 翻倍后一致：第 1 行 .024686875660、.123887605219、.851425519121。拟合本身还没有 `start=` / `iterate=0`，给定参数求值只能经 `predict(params=)` |
| C3 | 未做 | 新功能（分层贝叶斯混合 logit），留待后续一轮 |
| C4 | 未做 | 新功能（clogit / mixlogit 之后的得分检验），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 静默返回错误含义的数值

1. **A1 `clogit` 的 `predict(what="mean")` 返回线性指数。** 习题 1(h)：
   ```python
   import statspai as sp
   from dcm_data import read
   from dcfit import to_long
   h = read("Heating"); h["idcase"] = h.idcase.astype(int)
   H = to_long(h, ["ic", "oc"], case="idcase", choice="depvar")
   m = sp.clogit("chosen ~ ic + oc", data=H, group="idcase")
   m.predict(H)[:3]               # [-7.893, -8.521, -6.311]  = xb
   m.predict(H, what="link")[:3]  # [-7.893, -8.521, -6.311]  同上
   m.predicted_probs[:3]          # [0.0955, 0.0509, 0.4642]   这才是概率
   ```
   Stata：`clogit chosen ic oc, group(idcase)` 之后 `predict p`（默认 `pc1`）给组内概率
   0.0955、0.0509、0.4642；R `predict(mlogit)` 也给概率。`what="mean"` 在别的模型里是响应的
   期望（logit 的概率、Poisson 的均值），这里却静默地等于 `"link"`。用户以为拿到的是概率，
   直接求平均会得到负数的「份额」。
   **可能原因：** `clogit` 结果沿用了通用的 `EconometricResults.predict`，它对没有
   专门实现的模型把 `"mean"` 当作 `X b`；条件 logit 的均值需要在组内做 softmax。
   本书的处理：先取 `predict(newdata)` 的 `xb`，再在每个家庭内求 `exp(xb)/Σexp(xb)`。

## B. 约定与不便

1. **B1 `clogit` 结果 `predict()` 不带数据时报错。** 同上的 `m`：`m.predict()` 抛
   `NotImplementedError: In-sample fitted values not stored. Pass data= for out-of-sample prediction.`，
   但样本内概率已经存在 `m.predicted_probs` 里。建议 `predict()` 直接返回它（与 A1 一并修，
   `what="mean"` 返回组内概率）。

2. **B2 `sp.mixlogit` 只搜索标准差为正的一支。** 第 10 章，Train 的车辆数据：
   ```python
   veh = read("vehicle"); veh["neg_price"] = -veh.neg_price / 10000; veh["neg_opcost"] = -veh.neg_opcost
   m = sp.mixlogit(veh, y="chosen", chid="situation", panel_id="person",
                   x_fixed=["high_perf", "med_hi_perf"],
                   x_random=["electric", "hybrid", "neg_price", "neg_opcost", "range"],
                   random_dist={"neg_price": "lognormal", "neg_opcost": "lognormal", "range": "lognormal"},
                   n_draws=100, halton_burn=15, halton_shift=False, robust=False)
   m.model_info["log_likelihood"]   # -1306.3639，所有 sd 为正
   ```
   Stata：`mixlogit chosen high_perf med_hi_perf, rand(electric hybrid neg_price neg_opcost range) ln(3)
   group(situation) id(person) nrep(100) burn(15)` 从默认起点停在 −1306.6117，electric 的 SD 为
   −0.884；把 Stata 自己的估计取绝对值作为起点重估，得到 −1306.3639，与 StatsPAI 逐位一致（本书用这个
   作为对照）。Train 自己的结果（MLHS 抽样）里 price、range、hybrid 的 W 也是负的。
   总体上 `s` 的符号无关紧要，但在固定的模拟抽样下，`b + s z` 与 `b − s z` 的模拟似然不同，正负两支的
   最大值可以不同。StatsPAI 在 `_apply_draws` 里用 `|σ|`，只能找到正号一支的最大值；在别的数据上
   负号一支可能更高。建议：文档写明；或者优化时允许 `s` 取负号、最后报告时再取绝对值（Stata 的做法），
   或者提供起点 / 符号选项。

## C. 缺功能

1. **C1 `sp.mixlogit` 没有均匀分布。** 习题 3 的 `Elec.mxl3`（`wk` 均匀）、`Elec.mxl4`（再加
   `tod`、`seas` 对数正态，`opposite=` 翻转符号）、`Elec.mxl5`（相关系数）及其 LR / Wald / score
   检验都做不了。`random_dist` 只接受 `normal`、`lognormal`、`triangular`。Stata `cmxtmixlogit`
   有 `random(wk, uniform)`，R mlogit 有 `"u"`；Train 的 `mxlmsl.m` 还有截断正态（分布 3）、
   S_B（分布 4）和零均值正态的误差成分（分布 5）。另外 `correlated=True` 要求所有随机系数为正态，
   无法像 `Elec.mxl5` 那样让对数正态系数与其他系数相关。

2. **C2 `sp.mprobit` 没有新数据预测。** 习题 4(d)：把 `car` 的成本翻倍，看各方式份额的变化。R 用
   `predict(p1, newdata = Mo2)`，Stata 改数据后 `predict`。`sp.mprobit` 的结果只有估计样本的
   `model_info["probabilities"]`，没有 `predict(newdata)`，也不能给定参数求值（没有 `start=` /
   `iterate=0`）。源码里 `probabilities(theta, V)` 已经是现成的闭包，只差暴露出来。

3. **C3 没有分层贝叶斯混合 logit。** Train 第 12 章的 `mxlhb.m`（`A`、`D` 的 Gibbs 抽样加个体
   `β_n` 的 Metropolis 步）。StatsPAI 有 `sp.bayes_mnprobit`，但没有对应的 HB mixed logit；
   R 有 `bayesm::rhierMnlRwMixture`，Rossi–Allenby–McCulloch 那本书同样需要。Stata 的 `bayes:` 前缀
   不支持 `mixlogit` / `cmmixlogit`。

4. **C4 没有得分（LM）检验。** 习题 1(f) 的 `scoretest(mc, mi2)`、习题 3 的
   `scoretest(Elec.mxl4, correlation = TRUE)`。StatsPAI 有 `sp.lrtest` 和 `sp.test`（Wald），
   没有在受约束模型处算得分的检验。Stata 也没有对应命令，所以这一条只对 R 用户重要。

## 不是 StatsPAI 的问题

1. **Stata `nlogit` 的默认收敛标准停得太早。** 习题 2(c)（central / room 两个巢、共同 λ）：默认选项下
   Stata 的对数似然 −180.0230663、λ = 1.3635，加 `tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-10)`
   后为 −180.0230628、λ = 1.3621，与 `sp.nlogit` 一致（1.362095）。习题 2(d) 也有 1e-4 量级的差别。
   本书的 do 文件对所有 `nlogit` 都用了更紧的标准。

2. **Stata `mixlogit` 从默认起点停在较低的一支。** 见 B2：−1306.6117 对 −1306.3639。这是固定抽样下
   符号不对称造成的局部最大，不是 Stata 算错；本书用取绝对值后的重估作为对照。

3. **Stata `cmmprobit` 在本书的多项 probit 上不收敛。** 习题 4（无约束协方差）：从默认起点、
   2,000 个 Hammersley 点，对数似然在 25 次迭代后停在 −348.14573，此后只有 "backed up"；从
   StatsPAI 的估计出发、3,000 个点也一样（60 次迭代仍未收敛）；默认点数时报
   "flat region encountered" 后退出。停止处 Hessian 奇异（`/lnl3_3` 没有标准误），所以 Stata 的
   标准误不可用（cost 0.0919 对 StatsPAI 0.1024）。`sp.mprobit` 用数值积分，每维 20 点与 40 点的
   对数似然只差 3e-7，梯度范数 7e-9，是更可靠的一方。系数差 6e-2 以内（cost、time 和常数项 3e-3 以内），
   对数似然差 2.5e-5。这些 ❌ 记在 PARITY.md 里并注明原因。

4. **书中数字与本书复现的差别**（不是任何一方的错误）：
   - 习题 3 和第 10 章是模拟估计，R mlogit 的 Halton 序列（`halton = NA`）和 Train 的 MLHS 抽样
     都无法在 Python 或 Stata 里复现；StatsPAI 与 Stata 用同一组抽样，所以彼此一致，与书只在模拟误差内接近
     （第 10 章各均值在 Train 结果的半个标准误以内）。
   - 习题 4：R 把差分协方差 Cholesky 因子的第一个元素归一为 1，Stata 和 StatsPAI 把尺度备选项
     （car）的差分方差归一为 2，系数相差 √2 倍，协方差参数的尺度也不同。
