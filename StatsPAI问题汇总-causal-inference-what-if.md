# StatsPAI 问题汇总：Hernán & Robins《Causal Inference: What If》

- 复现范围：第二部分全部官方 Stata 代码（Program 11.1–17.5），见 `books/causal-inference-what-if/`
- StatsPAI 版本：1.46.6（Python 3.12）
- 对照基准：Stata 18
- 结果：427 ✅ · 2 ⚠️ · 1 ❌（3 处差异都不是 StatsPAI 算错）

## A. 数值错误

本书没有发现 StatsPAI 给出错误数值的情况。`sp.regress`（含 `weights=` + `cluster=`）、`sp.logit`
（同上，约 17.7 万行的人月数据）、`sp.glm`、`sp.iv`、`sp.ttest`、`sp.kaplan_meier`、`sp.ipw`
（点估计）、`sp.g_computation`（点估计）、`sp.lincom` 与 Stata 一致。

## B. 缺少的功能

1. **结构嵌套均值模型的 g-estimation**（第 14 章）：没有对应函数。网格搜索只能反复调用
   `sp.logit`，一参数和两参数的闭式解要自己写矩阵运算。
2. **结构嵌套加速失效时间模型（SNAFT）的 g-estimation**（Program 17.5）：没有对应函数
   （`sp.survreg` 是参数化 AFT，不是 g-estimation）。估计方程、人工删失、置信区间全部手写。
3. **生存结局的参数化 g-formula**（Program 17.4）和 IP 加权风险模型的标准化生存曲线（17.2–17.3）：
   没有封装函数，需要自己扩展人月数据、累乘 1 − hazard。
4. **`sp.g_computation` 的结果模型不能含处理×协变量交互项**（书中 Program 13.3 的
   `qsmk#c.smokeintensity`）。接口只接受 `covariates` 列名，处理变量单独传入；除了自己写
   `ml_Q` 估计器外无法指定交互。建议支持公式接口。
5. **`sp.margins_at` / `sp.margins` 只在估计样本上取平均**，没有 Stata `margins, noesample`
   那样的选项。书中的标准化在全部 1,629 人（含 63 名结局删失者）上取平均，只能手写
   `model.predict(data.assign(qsmk=a))`。直接用 `margins_at` 会得到不同的标准化均值
   （E[Y(0)] 相对差约 6%），用户容易误用。
6. **`sp.ipw` / `sp.g_computation` 不支持公式或分类变量**：书中的协变量含平方项和
   `ib(last).education` 等因子，需要手工构造全部哑变量和平方列。

## C. 易用性

1. **重抽样循环中重复告警**：bootstrap 循环（每次一个新样本）里，`sp.regress` 每次都发
   `AssumptionWarning`（缺失值删行），并会发出“This is one of N distinct specifications …
   fitted in this session”的多重检验提示。500 次重抽样产生数百条告警；对重抽样数据，第二条提示
   并不适用（是同一个设定拟合在不同样本上）。

   复现：
   ```python
   import numpy as np, statspai as sp
   from whatif_data import read_data, boot_samples
   d = read_data()
   for s in boot_samples("ch15", d):
       sp.regress("wt82_71 ~ qsmk", data=s)
   ```
2. **`sp.kaplan_meier(..., group="qsmk")` 的 `survival_table["group"]` 是字符串**
   （`"0.0"`、`"1.0"`），原列是数值；`table[table.group == 0]` 静默返回空表。
3. `sp.ipw(se_method="sandwich")` 的标准误（0.4871）小于 Stata 对固定权重做 `cluster(seqn)`
   的结果（0.5258）。前者计入了倾向得分的估计误差，理论上更恰当，不是错误；建议在文档里写明与
   “先算权重再加权回归”做法的区别。

## D. 书中代码与数据本身的问题

1. **Program 17.5 的估计方程是阶梯函数**：人工删失指示变量随 ψ 跳变，目标函数在
   ψ ∈ [−0.0512, −0.0426] 上恒等于最小值 0.0021517。Mata `optimize()` 停在区间内的 −0.0450；
   不同的优化器会给出区间内不同的点。置信区间端点（−0.2232、0.3332）是确定的。
2. **Program 17.4 的 bootstrap 程序与点估计用的模型不同**：bootstrap 里多了
   `c.smkintensity82_71`。两边都按原代码分别复现。
3. **Program 16.5 的命令写成 `c.wt7`**（`wt71` 的缩写），依赖 Stata 的变量名缩写功能。
4. **抽样**：Stata 与 NumPy 的随机数发生器不同，bootstrap 的重抽样由 `whatif_data.py` 用固定
   种子一次性生成，两边读同一份 CSV。因此 bootstrap 结果与书中印刷值不同，但两个程序之间逐次一致。
