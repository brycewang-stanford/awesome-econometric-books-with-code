# StatsPAI 问题汇总 — Gelman, Hill & Vehtari《Regression and Other Stories》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新发行版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`，并把下面各条在主分支（`6bd6a3677`，用
  `PYTHONPATH=src` 直接导入）上重跑：A1 在主分支上仍然存在；B1、B2、B3 已在 `[Unreleased]` 中修正。
- 范围：作者的 R 例子（GitHub `avehtari/ROS-Examples`，固定提交 `d35682d`）中第 6–15、19–22 章的回归。
  脚本在 [`books/gelman-hill-vehtari-ros/`](../books/gelman-hill-vehtari-ros/)，逐例报告见
  [`parity/PARITY.md`](../books/gelman-hill-vehtari-ros/parity/PARITY.md)（84 项：79 ✅ · 5 🎲 · 0 ⚠️ · 0 ❌）。
  书中几乎所有模型都用 rstanarm `stan_glm`（默认弱信息先验）拟合；样本量下后验中位数与最小二乘 / 极大似然
  估计在书中印出的位数上相同，所以逐个模型比较最小二乘 / 极大似然（精确）。另有 5 个模型在两边设定同样的
  显式先验，用 MCMC 比较后验均值（🎲，三倍蒙特卡洛标准误以内，最大 |Δ|/MCSE 2.54）。
- 复现数据：`read(...)` 来自 `books/gelman-hill-vehtari-ros/ros_data.py`（从作者仓库的固定提交下载 18 个
  数据文件到 `~/.cache/ros-data`）。数据全部公开，没有因数据而跳过的例子。
- **所有对照了的数字都一致**：`sp.regress`、`sp.logit`、`sp.poisson`、`sp.nbreg`（含 ln α 及其标准误）、
  `sp.ologit`（含切点）、`sp.glm`（分组二项）、`sp.ivreg`、`sp.lincom` 与 Stata 的相对差均不超过 1e-6，唯一例外是 wells 模型接近 0 的截距（0.00275，相对差 8.1e-5，绝对差 2e-7，见“不是 StatsPAI 的问题”）；
  `sp.bayes_regress`（normal、logit、poisson，含 offset）的后验均值与 Stata `bayes:` 在三倍 MCSE 内。
  下面只有口径问题和缺功能。

## 处理结果（StatsPAI main，2026-12-08）

本报告 4 条逐条处理完毕：3 条此前已修（已随 1.48.0 发布），1 条记为计划项未做；缺少的功能本轮不做。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 未做（计划项） | 原因确认：patsy 把纯分类项排在数值项之前，`sp.feols`（自带解析器）已是公式顺序。改成公式顺序会改变几乎所有公式估计器的系数顺序（数值不变），按位置读系数的代码会受影响，共线时丢哪一列也会变，所以要走 MIGRATION、在一个小版本里集中做并重录 Track A。改法已写进 StatsPAI `docs/dev/modules/formulas_covariates.md` |
| B1 | 此前已修 | 常数项统一为 `Intercept`，已随 1.48.0 发布 |
| B2 | 此前已修 | `sp.ivreg` 的顺序为 Intercept、内生、外生，已随 1.48.0 发布 |
| B3 | 此前已修 | `model_info['ancillary']` 给出 `/lnalpha` 与 `alpha`，已随 1.48.0 发布 |
| 缺少的功能 | 未做 | PSIS-LOO、robit、贝叶斯 GAM、自定义 Stan 似然、马蹄先验、`arm::matching` 规则、brms 联合 IV：本轮不开发，保留记录 |

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | 公式中的分类变量项总被排在数值变量之前（`weight ~ c_height + male + C(ethnicity)` 给出 Intercept, C(ethnicity)…, c_height, male），与 R `lm` 和 Stata 按公式顺序排列不同 | 口径（项的顺序） | 10, 12 |
| B1 | 常数项名称不统一：`sp.regress` 是 `Intercept`，`sp.nbreg` / `sp.poisson` 是 `_cons`（**`[Unreleased]` 已统一为 `Intercept`**） | 口径（已修正） | 15 |
| B2 | `sp.ivreg` 把内生变量排在最后，Stata `ivregress` 排在最前（**`[Unreleased]` 已改为 Intercept、内生、外生**） | 口径（已修正） | 21 |
| B3 | `sp.nbreg` 的 ln α 只在 `model_info["se_lnalpha"]` 和 `dispersion` 里，不在 `params` / 方差矩阵中（**`[Unreleased]` 已加 `model_info["ancillary"]`**） | 接口（已修正） | 15 |

## A1 分类变量项被排到数值变量之前

复现：

```python
import statspai as sp
from ros_data import read            # books/gelman-hill-vehtari-ros/
e = read("earnings"); e["c_height"] = e["height"] - 66
sp.regress("weight ~ c_height + male + C(ethnicity)", data=e).params.index.tolist()
# ['Intercept', 'C(ethnicity)[T.Hispanic]', 'C(ethnicity)[T.Other]', 'C(ethnicity)[T.White]', 'c_height', 'male']
```

Stata：`regress weight c_height male i.eth` 按变量表顺序给出 c_height、male、2.eth、3.eth、4.eth；
R `lm(weight ~ c_height + male + factor(ethnicity))` 也是公式顺序。估计值、标准误完全相同
（c_height 3.852134961960891，s.e. 0.2530673242），只是顺序不同。

可能原因：patsy 把不含数值因子的项（纯分类项）排在前面。影响：按位置读取系数、与 R / Stata 的回归表
对齐、以及共线时“丢掉公式中靠后的列”的规则（分类项被提前后，被丢掉的可能是数值列）。本书的做法是把
do 文件中的 `i.var` 也放到最前面。主分支 `6bd6a3677` 上仍然如此，`[Unreleased]` 没有相关条目。

## B1–B3（已在 `[Unreleased]` 中修正，仅记录）

- B1：1.47.0 中 `sp.nbreg(...).params` 的常数项叫 `_cons`，`sp.regress` 叫 `Intercept`。主分支上
  `sp.nbreg` 已给出 `Intercept`。
- B2：1.47.0 中 `sp.ivreg("postlet ~ C(site) + prelet + setting + (watched ~ encouraged)")` 把 `watched`
  排在最后；主分支上已是 Intercept、watched、C(site)…、prelet、setting。本书第 21 章按名称重排后比较，
  不受这一变化影响。
- B3：1.47.0 中 ln α 只能从 `model_info["dispersion"]`（α）和 `model_info["se_lnalpha"]` 取；主分支上
  `model_info["ancillary"]` 给出 `/lnalpha`（1.293662，s.e. 0.095484）和 `alpha`（3.646113），与
  Stata `_b[/lnalpha]`、`e(alpha)` 一致。

## 不是 StatsPAI 的问题

- rstanarm 的默认先验定义在中心化的预测变量上，并按 sd(y)/sd(x) 缩放，σ 的默认先验是指数分布；Stata
  `bayes:` 无法写出这些先验（σ² 只能用逆伽马等），所以 MCMC 比较在两边都改用显式的正态先验和
  σ² ~ IG(0.01, 0.01)。StatsPAI 的 `bayes_regress(prior="weakly_informative")` 有与 rstanarm 相近的
  指数先验，但 Stata 没有对应写法，未比较。
- 第 13 章 `logit switch dist100 arsenic` 的截距：Stata 默认收敛标准下是 0.0027488945，StatsPAI 是
  0.0027486711（把 `tol` 收紧到 1e-12 也不变），相对差 8.1e-5（仍算 ✅）。是 Stata `logit` 默认收敛标准
  在接近 0 的系数上提前停止，不是 StatsPAI 的问题。
- 书中用“两步 `stan_glm`”（第一阶段拟合值代入第二阶段）给出的 IV 标准误不对，书中自己也指出了；这里比较的是
  `sp.ivreg` 与 `ivregress 2sls, small` 的直接 2SLS。

## 缺少的功能（暂不开发，仅记录）

- PSIS-LOO、`loo_R2`、K 折交叉验证与 `loo_compare`（rstanarm / loo 包）：第 11、12、14 章。
- robit 回归（Student-t 连接函数的二元回归）：第 15 章。
- 贝叶斯广义可加模型（`stan_gamm4`，样条 / GAM）：第 22 章。
- 自定义似然的贝叶斯模型（Stan 程序，如高尔夫推杆的几何模型 `golf_trig.stan`）：第 22 章。
- 正则化马蹄先验（regularized horseshoe）的贝叶斯回归：第 12 章（学生成绩例子）。
- 与 `arm::matching` 相同规则（倾向得分 logit 上的最近邻、按原包的并列和放回规则）的匹配：第 20 章（儿童看护 IHDP 例子）。
- 带相关误差的贝叶斯联合 IV 模型（`brms` 多元模型）：第 21 章（智利学校例子）。
