# StatsPAI 问题汇总 — Khandker, Koolwal & Samad《Handbook on Impact Evaluation》（World Bank, 2010）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新版），2026-12-08；对照 Stata 18 MP。
  也查了 StatsPAI 主分支源码（`fc0722aeb`）和 `CHANGELOG.md` 的 `[Unreleased]`：下面 C1–C4 在主分支上仍然存在。
- 范围：Part 2 的 5 个练习 do-file（`random.do`、`psm.do`、`dd.do`、`iv.do`、`rd.do`），对应第 12–16 章。
  脚本在 [`books/khandker-impact-evaluation-handbook/`](../books/khandker-impact-evaluation-handbook/)，
  共 5 个章节脚本，接入 86 个可对照的例子（第 12 章 22 个，第 13 章 21 个，第 14 章 21 个，第 15 章 16 个，
  第 16 章 6 个）。
- **与 Stata 的逐例对照还没有做，要等数据。** 世界银行 Microdata Library（study 436）的数据要先在网页上
  接受使用条款才能下载，不能用脚本下载，也不能放进仓库。用户把 `hh_91.dta`、`hh_98.dta`、`hh_9198.dta`
  放进 `~/.cache/hie-data` 之后，按书的 [`README.md`](../books/khandker-impact-evaluation-handbook/README.md)
  跑 Stata 和 `tools/compare.py`，再把结果补进本文件。
- 已经做的检查：用变量名、类型、取值范围与真实数据相同的**合成数据**（按世界银行公开的数据字典构造，
  只放在临时目录）把 5 个 Python 脚本和 5 个 Stata do-file 都完整跑了一遍，再用 `tools/compare.py`
  逐例对照，以确认例子编号和系数名两边对得上。结果：
  84 ✅、1 ⚠️、1 ❌。⚠️ 和 ❌ 的原因见下面 B1、B2，都不是 StatsPAI 算错。合成数据的结果已删除，
  这些数字不代表真实数据上的结果。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | Becker–Ichino `attnd` 比较前向和后向距离时，对照组的倾向得分以 float 存储；两个距离之差小于约 1e-8 时，`attnd` 可能选中按双精度更远的对照，`sp.psmatch2(ties=True, common_support="treated")` 选更近的 | 约定差异（Stata 程序的精度问题） | 13 |
| C1 | `sp.pscore` 没有 `weights`：书中 `pscore ... [pw=weight]` 用加权 probit 估计得分，再在其上分块；StatsPAI 无法得到书中的分块，也无法得到建立在分块上的 `atts` 分层估计 | 缺功能 | 13, 14 |
| C2 | `sp.match(method="nnmatch")` 没有 `weights`：书中 `nnmatch ... [pw=weight], tc(att) m(1)` 用抽样权重加权匹配 | 缺功能 | 13 |
| C3 | 没有固定效应 IV 之后的 Davidson–MacKinnon 外生性检验（SSC `dmexogxt`，书中在每个 `xtivreg, fe` 之后都调用） | 缺功能 | 15 |
| C4 | `sp.psmatch2` 没有抽样权重参数。本书中不影响结果（见下），记录备查 | 缺功能（小） | 13 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 5 条逐条处理完毕：3 条已修，1 条部分修复，1 条不是问题；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_matching_a.py`、`tests/test_book_dec08_discovery.py` 和 `tests/test_book_dec08_nls_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 不是问题 | `attnd` 把倾向得分存成 float，两个距离只差约 1e-8 时可能选中按双精度更远的对照；StatsPAI 按双精度选更近的对照，是对的 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.pscore` 新增 `weights=`（加权 probit）和预先算好的得分输入 `pscore=`。与 Stata `probit d x1 x2 [pw=w]` 一致：x1 系数 .566051453821166（SE .110558082864456），ll −331.502946368943，5 个块的计数全对 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.match(method="nnmatch", weights=)` 移植 SSC `nnmatch.ado` 1.3.1 的 `[pw=]` 规则（按权重累计到 m 并含并列、加权插补、加权 K_m、加权方差与偏差校正）。23 组 Stata 18 运行（ATT / ATE / ATC、m = 1–4、robust 与 iid、sample 与 population、`biasadj`、`metric(maha)`、大量并列）全部一致到约 1e-14，例如 ATT m(1) robust(2) population：b 1.237886002886，se .271686492512072。单位权重时与不加权结果完全相同。负责人决定（2026-12-08）：nnmatch 的 `weights=` 按 ado 当作概率权重，加权方差保留 ado 的 K²+2K−K'，以与 ado 逐位一致 |
| C3 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.xtivreg(method="fe")` 计算 Davidson–MacKinnon 检验，存进 `model_info["dmexog"]`，`sp.estat(fit, "endogenous")` 返回它。与 SSC `dmexogxt` 一致到 1e-10：4.536934924644772，F(2,101)，p .01297703572395。xtivreg 的 re / be / fd 之后调用会报 `MethodIncompatibility`，不再返回误导的错误字典。子集形式 `dmexogxt varlist`（IV 扩充回归的卡方）没有做，留待后续 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.psmatch2` 新增抽样权重参数，与 Stata 一致：1.61745222929936（SE .22382685960004） |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

合成数据上没有发现。真实数据上的对照待做。

## B. 约定差异

1. **B1 `attnd` 的 float 精度。** `attnd.ado` 第 128–135 行用 `gen pscoreb = PSCORE if T==0`、
   `gen pscoref = ...` 记录最近对照的得分，没有写 `double`，所以这两个变量按 float 存储（约 7 位有效数字）。
   随后用 `fdiff < bdiff` 决定每个处理户取前向还是后向的对照。合成数据上有一个处理户，两个方向的距离分别是
   3.2446130e-06 和 3.2446571e-06（双精度），后向更近；按 float 存储的得分计算，前向反而更近。`attnd`
   因此取了前向对照，ATT 0.0827074；`sp.psmatch2(..., pscore="ps98", common_support="treated", ties=True)`
   取后向对照，ATT 0.0823813（相对差 3.9e-3，⚠️）。把双方的得分都换成 Stata 算出的同一组双精度得分，
   StatsPAI 的结果不变，说明差异只来自 `attnd` 的 float 存储。真实数据上是否出现这种几乎相等的距离要跑了才知道。
   StatsPAI 的做法是对的。如果要逐位复现书中数字，可以考虑像 `llr_stata_compat` 那样加一个兼容开关，
   在选方向时把对照得分四舍五入到 float。

2. **B2（合成数据特有，不是问题）** 合成数据中，户主为女性且不符合资格的家庭没有男性参与者，
   `etregress` 的处理方程（`sexhead`、`mchoice`、`mchsexhead`、常数项）沿一个方向几乎不可识别，标准误约 1e2–1e5。
   Stata 和 StatsPAI 在可识别的系数上一致，不可识别方向上停在不同的点（❌）。真实数据不一定有这种分离。

3. 两条说明，不算问题：
   - 书中老式 `ivreg` 用小样本自由度（N − k）算标准误；Stata 18 的 `ivregress 2sls` 默认用 N，要加 `small`。
     `sp.ivreg` 与 `ivreg` / `ivregress ..., small` 一致。
   - `regress ... [pw=weight]` 在 StatsPAI 中要写 `sp.regress(..., weights="weight", robust="hc1")`。
     只写 `weights=` 得到的是非稳健标准误。合成数据上这样写与 Stata 一致。

## C. 缺功能

1. **C1 `sp.pscore` 不能加权。** `psm.do` 第 17–21、41 行，`dd.do` 第 108、130 行：
   ```stata
   pscore dmmfd sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg [pw=weight], ///
          pscore(ps98) blockid(blockf1) comsup level(0.001)
   atts lexptot dmmfd, pscore(ps98) blockid(blockf1) comsup
   ```
   `pscore.ado` 只在 probit 中使用权重，分块和平衡检验（t 检验）不加权。StatsPAI 的绕法：
   ```python
   fit = sp.probit("dmmfd ~ sexhead + ...", d, weights="weight", robust="robust")
   d["ps98"] = fit.predict(d)          # 书中的得分；common support = 处理组得分的范围
   ```
   这样可以复现 `attnd`、`attr`、`attk` 和第 14 章的 PSM-DD（它们只用得分和 common support），但无法得到
   书中加权得分上的分块，所以 `atts` 只能在不加权的 `sp.pscore` 分块上对照（Stata 参考代码也另跑了一次不加权的
   `pscore`）。建议：`sp.pscore(..., weights=)`，或者允许传入已经估计好的得分（`pscore=` 列名），只做分块和平衡检验。

2. **C2 `nnmatch` 不能加权。** `psm.do` 第 58–59 行：
   ```stata
   nnmatch lexptot dmmfd sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg [pw=weight], tc(att) m(1)
   ```
   `sp.match(method="nnmatch", estimand="ATT", n_matches=1, metric="ivariance", vce="iid")` 只能不加权地对照
   （Stata 参考代码另跑不加权的 `nnmatch`）。书中加权的数字目前无法用 StatsPAI 得到。

3. **C3 没有 `dmexogxt`。** `iv.do` 第 53、57、75、79 行在 `xtivreg, fe` 之后做 Davidson–MacKinnon 外生性检验。
   StatsPAI 对截面 IV 有 `sp.estat(res, "endogenous")`（Durbin、Wu–Hausman，合成数据上与 `estat endogenous` 一致），
   对 `sp.xtivreg(method="fe")` 没有对应的检验。Stata 18 本身也没有内置命令（`dmexogxt` 来自 SSC，本机未安装）。

4. **C4 `sp.psmatch2` 没有抽样权重。** `attnd ... [pweight=weight], pscore(ps98)` 中的权重只用于估计得分；
   给定 `pscore()` 时它不起作用，所以本书不受影响。如果用户希望在 `sp.psmatch2` 内部估计加权得分，就需要这个参数。

## 不是 StatsPAI 的问题

- `iv.do` 第 54–55 行用男性的工具变量 `mch*` 估计女性参与 `dfmfd` 的村固定效应 IV，几乎可以肯定是笔误。
  移植时照原样复现（`ex15_3_f`），另加用女性工具变量 `fch*` 的 `ex15_3_f_fch`。
- `rd.do` 调用 2003 年的用户命令 `locpoly`；参考代码改用 Stata 内置的 `lpoly`（三角核、半宽 3、一阶），
  两者是否逐位相同尚未核对（本机没有装 `locpoly`）。
- `rd.do` 的精确断点设计删去了“合格但男女不都参与”或“不合格但有人参与”的家庭（第 15 行），合格一侧只剩男女都参与的家庭。
  这是书中的写法，照原样复现。
- 自助法：书中 `attk ..., bootstrap reps(50)` 没有设种子；`rd.do` 用种子 12345、12345、123。移植时用 NumPy
  按这些种子（`attk` 用 436）抽一次重抽样，写到数据缓存，Stata 读同一批重抽样，所以自助标准误可以精确对照，
  但不是书中的那一批随机数。
