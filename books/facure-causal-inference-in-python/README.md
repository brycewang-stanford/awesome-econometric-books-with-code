# Facure, *Causal Inference in Python* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference in Python" width="180" align="right">

Matheus Facure,
[*Causal Inference in Python: Applying Causal Inference in the Tech Industry*](https://www.oreilly.com/library/view/causal-inference-in/9781098140243/)
(O'Reilly, 2023; code and data under the MIT licence in
[matheusfacure/causal-inference-in-python-code](https://github.com/matheusfacure/causal-inference-in-python-code)).
The book's code uses statsmodels, linearmodels, scikit-learn, LightGBM,
cvxpy, fklearn and hand-written NumPy. Here every chapter that computes an
estimate, a test or a number (1–11) is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 150 of 151 results identical, 1 within 1e-2.**
Compared:
- coefficients, standard errors and N of every regression;
- t-tests, confidence intervals and power;
- propensity-score models, matching, IPW and doubly robust estimators;
- CATE models and their effect-by-quantile and cumulative effect curves;
- T-, X-, S- and R-learners and DML with linear base learners;
- 2×2, TWFE, saturated and staggered DiD, and Callaway–Sant'Anna;
- synthetic control weights, debiased SC and the book's synthetic DiD;
- geo-experiment designs and switchback IPW;
- 2SLS and the fuzzy RD as IV.

Full report: [`parity/PARITY.md`](parity/PARITY.md). Notes on StatsPAI, in Chinese:
[`StatsPAI问题汇总-facure-causal-inference-in-python-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-facure-causal-inference-in-python-done.md).

The one difference is not a wrong number in StatsPAI:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| `csdid`'s `estat simple` leaves out ATT(g, t) cells that are exactly 0 (`b[k]!=0` in its Mata code). Downloads are counts, so one post-treatment cell is 0. All 273 cells agree, and without that cell the average is csdid's 2.1117. | 1 ⚠️ | Chapter 8 |

## Run it

```bash
pip install statspai jupytext scikit-learn
python cip_data.py                     # downloads the data once (about 35 MB)
python ch05_propensity_score.py        # or open notebooks/ch05_propensity_score.ipynb
```

**Where the data come from.** The data sets are in the book's repository.
[`cip_data.py`](cip_data.py) downloads them from a fixed commit (`db72a50`)
into `~/.cache/facure-cip-data`, or `$FACURE_CIP_CACHE` if it is set. The
do-files in [`stata/`](stata/) read the same cache.

Stata's and NumPy's random numbers differ. So the book's simulations
(`np.random` with the book's seeds) and the benchmark scores of Chapter 6
are drawn once by the chapter scripts and written to `<cache>/sim/`, and the
do-files read them. Run a chapter script before its do-file.

The do-files need `synth`, `reghdfe`, `ftools`, `csdid` and `drdid`. The
book's own notebooks (code only) are in [`original/`](original/).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction to causal inference (sales and price cuts)](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 3/3 ✅ |
| 2 | [Randomised experiments and stats review](ch02_randomised_experiments.py) | [ipynb](notebooks/ch02_randomised_experiments.ipynb) | [do](stata/ch02.do) | 6/6 ✅ |
| 3 | [Graphical causal models (identification, selection bias)](ch03_graphical_models.py) | [ipynb](notebooks/ch03_graphical_models.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [The unreasonable effectiveness of linear regression](ch04_linear_regression.py) | [ipynb](notebooks/ch04_linear_regression.ipynb) | [do](stata/ch04.do) | 34/34 ✅ |
| 5 | [Propensity score (matching, IPW, doubly robust, continuous treatment)](ch05_propensity_score.py) | [ipynb](notebooks/ch05_propensity_score.ipynb) | [do](stata/ch05.do) | 21/21 ✅ |
| 6 | [Effect heterogeneity (CATE regression, gain curves)](ch06_effect_heterogeneity.py) | [ipynb](notebooks/ch06_effect_heterogeneity.ipynb) | [do](stata/ch06.do) | 11/11 ✅ |
| 7 | [Meta-learners (T, X, S, R / Double ML)](ch07_meta_learners.py) | [ipynb](notebooks/ch07_meta_learners.ipynb) | [do](stata/ch07.do) | 21/21 ✅ |
| 8 | [Difference-in-differences (TWFE, DR, staggered adoption)](ch08_difference_in_differences.py) | [ipynb](notebooks/ch08_difference_in_differences.ipynb) | [do](stata/ch08.do) | 22 ✅ · 1 ⚠️ |
| 9 | [Synthetic control (debiased SC, synthetic DiD)](ch09_synthetic_control.py) | [ipynb](notebooks/ch09_synthetic_control.ipynb) | [do](stata/ch09.do) | 8/8 ✅ |
| 10 | [Geo and switchback experiments](ch10_geo_switchback.py) | [ipynb](notebooks/ch10_geo_switchback.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Non-compliance and instruments (LATE, 2SLS, RDD as IV)](ch11_noncompliance_iv.py) | [ipynb](notebooks/ch11_noncompliance_iv.ipynb) | [do](stata/ch11.do) | 13/13 ✅ |

Not compared, and why:

- **Machine-learning models.** LightGBM is not a dependency of this
  repository, and Stata has nothing to compare boosted trees with.
  Chapter 6's prediction benchmark is scikit-learn's gradient boosting. It
  runs, and its scores are compared through the gain curves (Stata reads
  them from the cache). In Chapter 7 every learner (T, X, S, R) is built on
  **linear base learners** (OLS, logit), which follow the book's recipe and
  are checked against Stata.
- **Random resampling and Monte Carlo.** These are shown, not compared:
  - the block bootstrap of Chapter 8;
  - the RDD bootstrap of Chapter 11;
  - the S-learner bias simulation of Chapter 7;
  - the two 500-replication SC simulations of Chapter 9;
  - the 1,000-draw geo search and the switchback design simulations of
    Chapter 10.
- **Pictures only.** These are left out:
  - Chapter 3's d-separation checks (networkx, not a dependency);
  - Chapter 11's causal graphs (graphviz);
  - Chapter 7's LightGBM toy plots.

## Where the book's code was changed

- **cvxpy, which is not a dependency.** The book's constrained least
  squares (synthetic control, time weights and geo designs) is
  `sp.synth(special_predictors=..., v_method="equal",
  standardize_predictors=False)`.
  - A free intercept is fitted by demeaning both sides first.
  - Stata's `synth` reports weights rounded to three decimals, so both
    programs build the synthetic series from rounded weights.
  - The book's geo designs use cvxpy with `eps_abs=1`. Here they are solved
    exactly, so the selected geos can differ from the book's.
- **Covariate SC.** The predictor weights the book chooses by L-BFGS on the
  SC loss (Chapter 9) are not reproduced.
- **Chapter 7.** LightGBM base learners are replaced by OLS/logit. The
  S-learner is quadratic in the discount and interacted with every
  covariate. Cross-fitting folds are the book's (`KFold`, no shuffling), and
  the do-file builds the same consecutive blocks.
- **Gain curves.** `sp.cate_gain_curve(normalize=False)` replaces fklearn's
  relative cumulative gain.
- **Tied scores.** CATE scores are rounded to 8 decimals before ranking.
  Otherwise floating-point noise splits tied scores differently in the two
  programs.
- **Chapter 8, saturated cohort × date model.** Ŷ(0) is the fitted value
  minus the cell's own coefficient, where the book calls `predict()` with
  `treated=0`. That is the same number, but StatsPAI's `predict()` refuses
  these data (see the notes).

## How the numbers compare with the book's

- **Chapter 5.** `teffects nnmatch` reproduces the book's propensity-score
  matching only when Stata's logit runs with tight tolerances
  (`tol(1e-12) ltol(1e-14) nrtol(1e-14)`). At Stata's defaults the scores
  differ by about 1e-8 and some matches change.
- **Chapter 6 gain curves.** These follow StatsPAI's definition: the top
  round(N·j/100) units, with ties averaged. The book's
  `cumulative_effect_curve` keeps one unit more at each step.
- **Chapter 11, standard errors.** `sp.ivreg`'s default standard errors use
  N − K, so Stata's reference is `ivregress 2sls ..., small`. linearmodels'
  `unadjusted` uses N, so the book prints 80.53 where `sp.ivreg` gives
  80.54.

## Where the StatsPAI code needed care

| Python (book) | StatsPAI | Stata | Note |
|---|---|---|---|
| `smf.ols` | `sp.regress` | `regress` | `C()` terms come first in StatsPAI, so the Stata varlist lists `i.` terms first |
| `smf.wls(weights=)` | `sp.regress(weights=)` | `regress [aweight=]` | |
| `model.resid` | `model.residuals()` | `predict, resid` | |
| `smf.logit` | `sp.logit(tol=1e-12)` | `logit, tol(1e-12) ltol(1e-14) nrtol(1e-14)` | |
| hand-written PSM | `sp.match(method="nnmatch", estimand="ATE")` | `teffects nnmatch` | |
| hand-written IPW | `sp.ipw(normalize=False, se_method="sandwich")` | weighted means | `normalize=True` is `teffects ipw` |
| `doubly_robust()` | `sp.aipw(cross_fit=False, trim=0, se_method="sandwich")` | `teffects aipw` | the default influence-function SE is 7% larger in the Chapter 5 simulation |
| fklearn gain curves | `sp.cate_gain_curve(normalize=False)` | `gaincurve.ado` | NumPy rounding of the step sizes, `pd.qcut` bins |
| `cross_val_predict` + `sm.OLS` | `sp.dml(model_y=, model_d=, fold_indices=)` | `regress, noconstant vce(robust)` | HC0 = robust × √((N−1)/N) |
| `smf.ols(cov_type="cluster")` | `sp.regress(cluster=)`; `sp.feols("y ~ x \| city + date", vcov={"CL1": "city"})` | `regress, vce(cluster)`; `reghdfe` | |
| (not in the book) | `sp.callaway_santanna(parity="stata")` | `csdid` + `estat simple` | see the ⚠️ above |
| cvxpy SC | `sp.synth(special_predictors=..., v_method="equal", standardize_predictors=False)` | `synth ..., customV()` | |
| `IV2SLS` | `sp.ivreg("y ~ (d ~ z) + x")` | `ivregress 2sls ..., small` | StatsPAI lists the endogenous regressor last |
