# Chernozhukov, Hansen, Kallus, Spindler and Syrgkanis, *Applied Causal Inference Powered by ML and AI* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Causal Inference Powered by ML and AI" width="180" align="right">

Victor Chernozhukov, Christian Hansen, Nathan Kallus, Martin Spindler and
Vasilis Syrgkanis,
[*Applied Causal Inference Powered by ML and AI*](https://causalml-book.org/)
(2024, free online). The book's code is a set of Jupyter notebooks, in
Python and in R, in
[CausalAIBook/MetricsMLNotebooks](https://github.com/CausalAIBook/MetricsMLNotebooks).
The Python notebooks use scikit-learn, statsmodels, `hdmpy` (a port of R's
`hdm`), DoubleML, EconML and `rdrobust`. Here every notebook that produces
an estimate, a test or a number with a Stata counterpart is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 118 of 121 compared results agree to 1e-4 (✅), 3 within 1% (⚠️), none further apart; every ⚠️ has its reason in [parity/PARITY.md](parity/PARITY.md).** The comparisons cover:

- least squares with classical, HC0, HC1, HC3 and clustered standard
  errors, on designs of up to 980 columns, and out-of-sample R²;
- the rigorous lasso and post-lasso (Stata's `rlasso`, lassopack), double
  lasso and partialling out;
- double/debiased ML with cross-fitting: the partially linear model, the
  interactive model (ATE), the partially linear IV model, the interactive IV
  model (LATE) and the doubly robust DiD ATT;
- Anderson–Rubin-type confidence sets, the Cinelli–Hazlett sensitivity
  analysis (`sensemakr`) and the notebooks' DML sensitivity bounds;
- 2SLS, regression discontinuity (`rdrobust`), risk ratios (`csi`);
- every Monte Carlo study ported, on the same draws in both programs.

The full report is in [`parity/PARITY.md`](parity/PARITY.md).
The book's Python notebooks are in [`original/`](original/).

## Run it

```bash
pip install statspai scikit-learn patsy jupytext
python cml_data.py                 # downloads the data once (for the Stata run)
python ch04_dml.py                 # or open notebooks/ch04_dml.ipynb
```

**Where the data come from.** The notebooks read the `data/` folder of the
book's repository. [`cml_data.py`](cml_data.py) downloads each file once,
from a fixed commit (`bdf652a`), into `~/.cache/causalml-data` (or
`$CAUSALML_CACHE`). The do-files read the same files.

**Random draws.** Stata and NumPy draw different random numbers. Each
chapter script makes the notebooks' draws with the notebooks' seeds
(simulated data, train/test splits, cross-fitting folds, bootstrap draws)
and saves them to `<cache>/sim/`; the do-files read them. Run a chapter
script before its do-file. The folds are those of the notebooks:
`kfold_ids` in [`cmfit.py`](cmfit.py) gives scikit-learn's
`KFold(k, shuffle=True, random_state=123)` as one label per row.

**The rigorous lasso.** The notebooks use `hdmpy`, which follows R's
`hdm::rlasso`. `sp.rlasso` reproduces `hdm` to all digits (checked against
R). Stata's `rlasso` (lassopack) iterates the penalty loadings
differently; `sp.rlasso(..., control={"iteration": "lassopack"})` follows
it, and the compared numbers use that scheme: `post=False` is
`rlasso, robust lassopsi` with `predict, xb lasso`, `post=True` is
`rlasso, robust` with `predict, xb ols`. Where the two schemes differ, the
book's (hdm) number is printed beside the compared one.

## Chapters

The chapter numbers follow the order of the notebook modules.

| Ch. | Module | Notebooks | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | PM1 | [Linear regression: overfitting, wage prediction, the gender wage gap](ch01_linear_regression.py) | [ipynb](notebooks/ch01_linear_regression.ipynb) | [do](stata/ch01.do) | 19 ✅ |
| 2 | PM2 | [Penalized regression, double lasso, heterogeneous effects, convergence](ch02_penalized_regression.py) | [ipynb](notebooks/ch02_penalized_regression.ipynb) | [do](stata/ch02.do) | 19 ✅ |
| 3 | PM3 | [Nonlinear ML for wage prediction (least squares and lasso part)](ch03_nonlinear_prediction.py) | [ipynb](notebooks/ch03_nonlinear_prediction.ipynb) | [do](stata/ch03.do) | 6 ✅ |
| 4 | PM4 | [DML: 401(k), convergence, gun ownership](ch04_dml.py) | [ipynb](notebooks/ch04_dml.ipynb) | [do](stata/ch04.do) | 14 ✅ |
| 6 | CM1 | [Randomised trials: vaccines, regression adjustment, the Penn bonus experiment](ch06_rct.py) | [ipynb](notebooks/ch06_rct.ipynb) | [do](stata/ch06.do) | 16 ✅ · 2 ⚠️ |
| 7 | CM2 | [Collider bias](ch07_collider_bias.py) | [ipynb](notebooks/ch07_collider_bias.ipynb) | [do](stata/ch07.do) | 3 ✅ |
| 9 | AC1 | [Sensitivity analysis (Darfur) and proxy controls](ch09_sensitivity_proxies.py) | [ipynb](notebooks/ch09_sensitivity_proxies.ipynb) | [do](stata/ch09.do) | 8 ✅ · 1 ⚠️ |
| 10 | AC2 | [DML with instruments: AJR, 401(k), weak instruments](ch10_dml_iv.py) | [ipynb](notebooks/ch10_dml_iv.ipynb) | [do](stata/ch10.do) | 10 ✅ |
| 12 | T | [Difference in differences: the minimum wage](ch12_did_minimum_wage.py) | [ipynb](notebooks/ch12_did_minimum_wage.ipynb) | [do](stata/ch12.do) | 15 ✅ |
| 13 | T | [Regression discontinuity: Progresa](ch13_rd_progresa.py) | [ipynb](notebooks/ch13_rd_progresa.ipynb) | [do](stata/ch13.do) | 8 ✅ |

Not covered:

- **PM5 (ch05)**: autoencoders and DML with BERT text features — neural
  networks only.
- **CM3 (ch08)**: back-door and do-calculus identification on DAGs
  (`pgmpy`, `dosearch`) — no estimate. The same holds for PM4's
  `identification-analysis-of-401-k-example-w-dags` and CM2's DAG cell.
- **T: CATE estimation and inference (ch11)**: causal forests, XGBoost
  learners and EconML on the notebooks' own data generator; the best linear
  predictor and group effects sit on top of those learners.
- **PM3's function approximation** by trees, forests and neural nets.
- **Learners tuned by cross-validation or random draws** (LassoCV,
  RidgeCV, ElasticNetCV, LogisticRegressionCV, random forests, boosting,
  trees, neural nets, AutoML, stacking): run with StatsPAI/scikit-learn
  where cheap and shown, not compared. Their CV grids and bootstrap draws
  have no Stata twin. In their place the chapters compare least squares, the
  rigorous lasso and an unpenalised logit on the same folds.
- **AC1's proxy-control simulation** (100 replications of cross-validated
  lasso) and its birth-weight example (data outside the book's repository).
- **The RD notebook's first estimate**, which uses the `rdd` package's
  Imbens–Kalyanaraman bandwidth, and its ML-adjusted estimates.

## Where the StatsPAI code needed care

| Book (Python) | StatsPAI | Stata | Why |
|---|---|---|---|
| `hdmpy.rlasso(X, y, post=...)` | `sp.rlasso(X, y, post=..., control={"iteration": "lassopack"})` | `rlasso y X, robust [lassopsi]`, `predict, xb lasso` / `xb ols` | the default `iteration="hdm"` is the book's; lassopack iterates the loadings differently |
| the notebooks' `dml()` (PLR) | `sp.dml(..., model="plr", fold_indices=labels)` | residuals by fold, `mean(ry·rd)/mean(rd²)` | scikit-learn learners plug in; `fold_indices` takes the book's folds |
| `dr()` (IRM, trimming 0.01) | `sp.dml(..., model="irm", trimming_threshold=0.01)` | outcome regressions by treatment arm, `logit`, the AIPW score | checked to equal the book's formula |
| PLIV `dml()` | `sp.dml(..., model="pliv", instrument=..., n_folds=k)` | the IV moment by hand; `ivregress 2sls ..., noconstant vce(robust)` for proxy controls | `n_folds` must match the folds passed (in StatsPAI 1.48.0 it is taken from `fold_indices` when left at its default) |
| a custom estimator class | `RegressorMixin, BaseEstimator` in that order | — | with the mixin second, scikit-learn ≥ 1.6 does not see a classifier, and `sp.dml` takes hard labels |
| `sm.OLS` on a rank-deficient design | `ls_rankdef` in [`cmfit.py`](cmfit.py) (pinv at numpy's rank tolerance) | the same pseudo-inverse in Mata ([`stata/mnls.ado`](stata/mnls.ado)) for the gun data (ch04) and the flexible wage design (ch02); `regress` in ch06 | `regress` drops columns, and with columns collinear only up to rounding the answer depends on which; `sp.regress(collinear="pinv")` gives the minimum-norm coefficients but no robust variance |
| `LinearRegression()` as a cross-fit learner | `sp.regress(..., collinear="pinv")`, wrapped as `LeastSquares` in [`cmfit.py`](cmfit.py) | `regress` / `mnls` by fold | recent scikit-learn cuts singular values below 1e-6, which changes the fit of nearly collinear designs of full rank |
| `rdrobust(x, y, rho=1, masspoints="off")` | `sp.rdrobust(..., rho=1, masspoints="off")`, conventional estimate and robust s.e. from `model_info` | `rdrobust ..., rho(1) masspoints(off)`: `e(tau_cl)`, `e(se_tau_rb)` | — |
| the R notebook's `sensemakr` | `sp.sensemakr(..., benchmark=["female"], kd=[1, 2, 3])` | `sensemakr ..., benchmark(female) kd(1 2 3)` | — |
| `Table2x2(...).riskratio_confint()` | by hand (log scale) | `csi` | — |
| `LogisticRegression()` (L2, C = 1) | unpenalised `Logit` in [`cmfit.py`](cmfit.py) | `logit` | Stata has no penalised logit; the notebook's version is shown |
| HC0 | `robust="hc0"` | `regress, vce(robust)`, rescaled by (n−k)/n | Stata's `robust` is HC1 |

## Notes on the book's code

- PM1's wage-gap notebook fills its last table with the full-sample lasso
  estimate in the subsample row; both are computed here.
- The AC1 notebook's `dml()` regresses the global `resY` (full-sample
  lasso) when it clusters, not the cross-fitted residual; the cross-fitted
  one is used here.
- CM1's Penn notebook fits the interactive model with statsmodels' `pinv`;
  on this rank-deficient design (242 columns, rank 203) it returns −1.1·10⁷.
  At the usual rank tolerance the estimate is −0.0752.
- PM2's linear-penalized-regression notebook seeds Python's `random`
  module, which NumPy does not use; `np.random.seed(1)` is used instead.
- PM2's orthogonal-estimation notebook runs 10,000 replications; 100
  (seeds 0–99) are run and compared here, on the same draws in both
  programs.
