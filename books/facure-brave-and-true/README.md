# Facure, *Causal Inference for the Brave and True* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference for the Brave and True" width="180" align="right">

Matheus Facure Alves,
[*Causal Inference for the Brave and True*](https://matheusfacure.github.io/python-causality-handbook/)
(free online, MIT licence). The book's code uses statsmodels, linearmodels,
scikit-learn, LightGBM, cvxpy and hand-written NumPy. Here every chapter
that computes an estimate, a test or a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time: Part I (chapters 1–16), Part II
(chapters 17–25) and the five appendix notebooks, numbered 26–30 here.

**Parity with Stata: 200 of 204 results identical, 4 within 1e-2.** Compared: coefficients, standard errors
and N of every regression, t-tests and means, IV and LATE estimates,
matching, IPW and doubly robust estimators, fixed effects, synthetic
control weights and gaps, RD fits, DiD and SDID estimates and weights,
cross-fitted DML, and the cumulative effect and gain curves of the
heterogeneity chapters. Full report: [`parity/PARITY.md`](parity/PARITY.md);
notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-facure-brave-and-true-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-facure-brave-and-true-done.md).

None of the differences is a wrong number in StatsPAI:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| `sp.aipw` standard error from the influence function, `teffects aipw` from M-estimation (2e-4) | 1 ⚠️ | Chapter 12 |
| Nearest-neighbour RD standard errors follow rdrobust 4.0.0 (R gives StatsPAI's numbers to 1e-11), Stata has rdrobust 11.1.1 | 1 ⚠️ | Chapter 16 |
| `sp.dml` regresses residual on residual without an intercept (HC0), `ddml` with one (HC1): 1e-4 | 1 ⚠️ | Chapter 22 |
| An effect that is exactly 0: `regress` gives 0, the closed-form slope −1e-16 | 1 ⚠️ | Chapter 23 |

## Run it

```bash
pip install statspai jupytext scikit-learn
python fb_data.py                      # downloads the data once (about 15 MB)
python ch10_matching.py                # or open notebooks/ch10_matching.ipynb
```

**Where the data come from.** The book's data sets are in its repository,
[matheusfacure/python-causality-handbook](https://github.com/matheusfacure/python-causality-handbook).
[`fb_data.py`](fb_data.py) downloads them from a fixed commit (`4df1445`)
into `~/.cache/facure-data` (or `$FACURE_CACHE`); Chapter 14's `wage_panel`
data come from a fixed commit of
[linearmodels](https://github.com/bashtage/linearmodels). The do-files in
[`stata/`](stata/) read the same cache. Stata's and NumPy's random numbers
differ, so the book's simulations (`np.random` with the book's seeds) and its
random train/test splits are drawn once by the chapter scripts and written
to `<cache>/sim/`, and the do-files read them: run a chapter script before
its do-file. The do-files need `synth`, `sdid`, `reghdfe`, `ftools`,
`rdrobust`, `ddml` and `pystacked`. The book's own notebooks (code only) are
in [`original/`](original/).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction to causality (tablets in schools)](ch01_introduction_to_causality.py) | [ipynb](notebooks/ch01_introduction_to_causality.ipynb) | [do](stata/ch01.do) | 2/2 ✅ |
| 2 | [Randomised experiments](ch02_randomised_experiments.py) | [ipynb](notebooks/ch02_randomised_experiments.ipynb) | [do](stata/ch02.do) | 2/2 ✅ |
| 3 | [Stats review: standard errors, confidence intervals, tests, p-values](ch03_stats_review.py) | [ipynb](notebooks/ch03_stats_review.ipynb) | [do](stata/ch03.do) | 6/6 ✅ |
| 5 | [Linear regression, Frisch–Waugh–Lovell](ch05_linear_regression.py) | [ipynb](notebooks/ch05_linear_regression.ipynb) | [do](stata/ch05.do) | 5/5 ✅ |
| 6 | [Grouped and dummy regression](ch06_grouped_and_dummy_regression.py) | [ipynb](notebooks/ch06_grouped_and_dummy_regression.ipynb) | [do](stata/ch06.do) | 10/10 ✅ |
| 7 | [Beyond confounders (good and bad controls)](ch07_beyond_confounders.py) | [ipynb](notebooks/ch07_beyond_confounders.ipynb) | [do](stata/ch07.do) | 13/13 ✅ |
| 8 | [Instrumental variables (quarter of birth, weak instruments)](ch08_instrumental_variables.py) | [ipynb](notebooks/ch08_instrumental_variables.ipynb) | [do](stata/ch08.do) | 9/9 ✅ |
| 9 | [Non-compliance and LATE](ch09_noncompliance_and_late.py) | [ipynb](notebooks/ch09_noncompliance_and_late.ipynb) | [do](stata/ch09.do) | 4/4 ✅ |
| 10 | [Matching (nearest neighbour, bias correction)](ch10_matching.py) | [ipynb](notebooks/ch10_matching.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Propensity score (IPW, matching on the score)](ch11_propensity_score.py) | [ipynb](notebooks/ch11_propensity_score.ipynb) | [do](stata/ch11.do) | 7/7 ✅ |
| 12 | [Doubly robust estimation](ch12_doubly_robust_estimation.py) | [ipynb](notebooks/ch12_doubly_robust_estimation.ipynb) | [do](stata/ch12.do) | 1 ✅ · 1 ⚠️ |
| 13 | [Difference-in-differences](ch13_difference_in_differences.py) | [ipynb](notebooks/ch13_difference_in_differences.ipynb) | [do](stata/ch13.do) | 3/3 ✅ |
| 14 | [Panel data and fixed effects](ch14_panel_data_and_fixed_effects.py) | [ipynb](notebooks/ch14_panel_data_and_fixed_effects.ipynb) | [do](stata/ch14.do) | 7/7 ✅ |
| 15 | [Synthetic control (placebo inference)](ch15_synthetic_control.py) | [ipynb](notebooks/ch15_synthetic_control.ipynb) | [do](stata/ch15.do) | 5/5 ✅ |
| 16 | [Regression discontinuity (sharp, kernel, fuzzy)](ch16_regression_discontinuity.py) | [ipynb](notebooks/ch16_regression_discontinuity.ipynb) | [do](stata/ch16.do) | 14 ✅ · 1 ⚠️ |
| 17 | [Predictive models 101](ch17_predictive_models.py) | [ipynb](notebooks/ch17_predictive_models.ipynb) | [do](stata/ch17.do) | 3/3 ✅ |
| 18 | [Heterogeneous treatment effects and personalization](ch18_heterogeneous_effects.py) | [ipynb](notebooks/ch18_heterogeneous_effects.ipynb) | [do](stata/ch18.do) | 6/6 ✅ |
| 19 | [Evaluating causal models (sensitivity bands, cumulative curves)](ch19_evaluating_causal_models.py) | [ipynb](notebooks/ch19_evaluating_causal_models.ipynb) | [do](stata/ch19.do) | 6/6 ✅ |
| 20 | [Plug-and-play estimators (transformed outcome)](ch20_plug_and_play_estimators.py) | [ipynb](notebooks/ch20_plug_and_play_estimators.ipynb) | [do](stata/ch20.do) | 12/12 ✅ |
| 21 | [Meta learners (S, T, X)](ch21_meta_learners.py) | [ipynb](notebooks/ch21_meta_learners.ipynb) | [do](stata/ch21.do) | 8/8 ✅ |
| 22 | [Debiased/orthogonal machine learning](ch22_debiased_orthogonal_ml.py) | [ipynb](notebooks/ch22_debiased_orthogonal_ml.ipynb) | [do](stata/ch22.do) | 8 ✅ · 1 ⚠️ |
| 23 | [Effect heterogeneity and nonlinearity](ch23_effect_heterogeneity_nonlinearity.py) | [ipynb](notebooks/ch23_effect_heterogeneity_nonlinearity.ipynb) | [do](stata/ch23.do) | 19 ✅ · 1 ⚠️ |
| 24 | [The difference-in-differences saga (staggered adoption)](ch24_diff_in_diff_saga.py) | [ipynb](notebooks/ch24_diff_in_diff_saga.ipynb) | [do](stata/ch24.do) | 9/9 ✅ |
| 25 | [Synthetic difference-in-differences](ch25_synthetic_diff_in_diff.py) | [ipynb](notebooks/ch25_synthetic_diff_in_diff.ipynb) | [do](stata/ch25.do) | 8/8 ✅ |
| 26 | [Appendix: debiasing with orthogonalization](ch26_debiasing_with_orthogonalization.py) | [ipynb](notebooks/ch26_debiasing_with_orthogonalization.ipynb) | [do](stata/ch26.do) | 5/5 ✅ |
| 27 | [Appendix: debiasing with propensity score](ch27_debiasing_with_propensity_score.py) | [ipynb](notebooks/ch27_debiasing_with_propensity_score.ipynb) | [do](stata/ch27.do) | 8/8 ✅ |
| 28 | [Appendix: when prediction fails](ch28_when_prediction_fails.py) | [ipynb](notebooks/ch28_when_prediction_fails.ipynb) | [do](stata/ch28.do) | 4/4 ✅ |
| 29 | [Appendix: prediction metrics for causal models](ch29_prediction_metrics.py) | [ipynb](notebooks/ch29_prediction_metrics.ipynb) | [do](stata/ch29.do) | 9/9 ✅ |
| 30 | [Appendix: conformal inference for synthetic control](ch30_conformal_synthetic_control.py) | [ipynb](notebooks/ch30_conformal_synthetic_control.ipynb) | [do](stata/ch30.do) | 1/1 ✅ |

Chapter 4 (graphical causal models) draws graphs and computes nothing.
The appendix notebooks are numbered in the order of the book's table of
contents: 26 *Debiasing with Orthogonalization*, 27 *Debiasing with
Propensity Score*, 28 *When Prediction Fails*, 29 *Prediction Metrics for
Causal Models*, 30 *Conformal Inference for Synthetic Control*.

Not compared, and why:

- **Machine-learning models.** LightGBM is not a dependency of this
  repository; the book's LightGBM learners are replaced by scikit-learn's
  gradient boosting with the same depth and leaf sizes, and the random
  forests are kept. They run (often through StatsPAI: `sp.metalearner`,
  `sp.dml`, `sp.cate_gain_curve`) but Stata has no counterpart, so each of
  those chapters also runs a **linear version** of the same learner —
  T- and X-learners, the transformed-outcome CATE model, the R-learner and
  DML with linear nuisance models — and that version is compared.
- **Random resampling.** Bootstrap standard errors (Chapters 11, 12, 16),
  the placebo standard errors of SDID (Chapter 25) and the book's weighted
  resamples (Chapter 27) are shown, not compared; Chapter 27 compares the
  weighted correlations the resamples estimate.
- **Conformal inference** (Chapter 30): Stata has no implementation, and R's
  `scinference` fails on these data; the synthetic control behind it is
  compared.
- **Not identified:** the book's relative-time event study of Chapter 24
  (no never-treated cohort) is the minimum-norm solution of a rank-deficient
  regression and is shown only.

## Where the book's code was changed

- The book's random train/test splits without a seed (Appendix 26, 29) use
  `random_state=123`; every split is written to the cache for Stata.
- scikit-learn renamed `loss="ls"` to `"squared_error"` (Chapters 17, 28).
- `sp.ttest` replaces the hand-written confidence intervals; `sp.regress`
  replaces the hand-written slope `elast` / `sensitivity` of Chapters 19–26.
- Predicted sensitivities that are differences of two predictions are
  rounded to 8 decimals before ranking (Chapters 19, 22, 26): the
  floating-point noise of the difference would otherwise split days with the
  same features at random. Ranked data keep the order of the data for ties
  (stable sort), in both programs.
- Chapter 10: the book's first matching pairs each trainee with a
  non-trainee of exactly the same age. `teffects nnmatch ..., ematch(age)`
  refuses these data (one non-trainee has no trainee of its age), so the
  `sp.match` / `teffects nnmatch` comparison matches on the nearest age
  without exact matching.

## How the numbers compare with the book's

- `smf.wls` keeps observations with zero kernel weight, which only inflates
  the degrees of freedom; Stata and StatsPAI drop them, so the RD standard
  errors of Chapter 16 are slightly larger than the book's.
- linearmodels' clustered standard errors (Chapter 14) have no small-sample
  correction; Stata's and StatsPAI's do.
- Stata's `synth` reports donor weights rounded to three decimals and builds
  the synthetic series from them; Chapters 15 and 30 compare series built
  from the rounded weights in both programs, and print the exact ones.
- Chapter 25: the book solves the SDID weight problems exactly with
  `cvxpy`; `sp.sdid`, like R's `synthdid` and Stata's `sdid`, uses
  Frank–Wolfe iterations. The ATT is −15.60 in all three.
- Chapter 22: with linear nuisance models and `weekday` as a number (the
  book's feature list), DML does not remove the weekday confounding; the
  boosting version does. Both are shown.

## Where the StatsPAI code needed care

| Python (book) | StatsPAI | Stata | Note |
|---|---|---|---|
| `smf.ols` | `sp.regress` | `regress` | `C()` terms come first in StatsPAI, so the Stata varlist lists `i.` terms first |
| `smf.wls(weights=)` | `sp.regress(weights=)` | `regress [aweight=]` | |
| `IV2SLS(...).fit()` | `sp.ivreg(robust="hc0")` | `ivregress 2sls, vce(robust)` | StatsPAI lists the endogenous regressor last (`endoglast.ado`) |
| `PanelOLS(entity_effects=True)` | `sp.panel(method="fe", cluster=)` | `xtreg, fe vce(cluster)` | |
| `PanelOLS(entity_effects, time_effects)` | `sp.feols("y ~ x \| nr + year", vcov={"CL": "nr+year"})` | `reghdfe, absorb() vce(cluster nr year)` | `vcov="twoway"` needs pyfixest |
| hand-written matching | `sp.match(method="nnmatch", bias_adjust=)` | `teffects nnmatch` | |
| hand-written IPW | `sp.ipw(normalize=False)`; `normalize=True, se_method="sandwich"` | `teffects ipw` | |
| `doubly_robust()` | `sp.aipw(cross_fit=False, trim=0)` | `teffects aipw` | |
| `fmin_slsqp` / `cvxpy` synthetic control | `sp.synth(special_predictors=..., v_method="equal", standardize_predictors=False)` | `synth ..., customV()` | `customV()` = predictor variances undoes `synth`'s scaling |
| kernel-weighted RD | `sp.rdrobust(h=)` | `rdrobust, h()` | conventional estimate in `model_info["conventional"]` |
| `cumulative_gain` | `sp.cate_gain_curve(normalize=False)` | `gaincurve.ado` | 100 equal steps; tied scores enter with fractional weights |
| S/T/X learners | `sp.metalearner(learner=...)`, `sp.predict_cate` | `regress`, `logit`, `predict` | |
| `cross_val_predict` + OLS | `sp.dml(fold_indices=list(KFold(5).split(df)))` | `ddml partial, foldvar()` | |
| SDID with `cvxpy` | `sp.sdid(treat=...)` | `sdid` | |
| conformal SC by hand | `sp.conformal_synth` | — | |
