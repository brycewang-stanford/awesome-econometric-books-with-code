# Békés & Kézdi, *Data Analysis for Business, Economics, and Policy* — in StatsPAI

<img src="cover.jpg" alt="Cover of Data Analysis for Business, Economics, and Policy" width="180" align="right">

Gábor Békés and Gábor Kézdi, *Data Analysis for Business, Economics, and
Policy* (Cambridge University Press, 2021). The case studies of the book are
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time. The reference is the authors'
own Stata code
([gabors-data-analysis/da_case_studies](https://github.com/gabors-data-analysis/da_case_studies),
copied to [`original/`](original/)); where a case study has only R or Python
code (most of Chapters 15–17), the do-file in [`stata/`](stata/) was written
for this port.

**Parity with Stata: 385 of 393 results identical, 3 within 1e-2, 5 differ (all in Chapter 24's synthetic control: Stata's `synth, nested` stops at a worse optimum, and `sp.synth`'s regression-based V mishandles collinear predictors, problem A1).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-bekes-kezdi-data-analysis-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-bekes-kezdi-data-analysis-done.md).

## Run it

```bash
pip install statspai jupytext
python bk_data.py                          # downloads the authors' data from OSF once (~1.2 GB)
python bk_sim.py                           # writes the shared random draws
python ch10_multiple_regression.py         # or open notebooks/ch10_multiple_regression.ipynb
```

**Where the data come from.** The authors publish every data set on OSF
([osf.io/7epdj](https://osf.io/7epdj/)). [`bk_data.py`](bk_data.py) downloads
the files the chapters use into `~/.cache/bekes-kezdi-data` (or
`$BEKES_CACHE`) and checks their SHA-256. Most are small; the airline panel of
Chapter 22 is 860 MB. The do-files in [`stata/`](stata/) read the same cache.

**Random numbers.** Stata, R and NumPy draw different random numbers, so
[`bk_sim.py`](bk_sim.py) draws once, with fixed seeds, everything the book
leaves to chance: the simulations and bootstraps of Chapters 3, 5, 7, 9 and 12, the
training/test splits and cross-validation folds of Chapters 13–17 (keyed by
an observation id, so both sides put the same rows in the same fold), and the
random choice of a pseudo-intervention in Chapter 24. Python and Stata read
the same files, so the two agree with each other; the numbers that depend on
a split differ from the book's.

## Chapters

| Ch. | Topic (case studies) | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Preparing data (hotels Vienna; football managers; immunization)](ch02_preparing_data.py) | [ipynb](notebooks/ch02_preparing_data.ipynb) | [do](stata/ch02.do) | 10/10 ✅ |
| 3 | [Exploratory data analysis (hotels Vienna and London; football home advantage; height and income; Japanese cities; simulated distributions)](ch03_exploratory_data_analysis.py) | [ipynb](notebooks/ch03_exploratory_data_analysis.ipynb) | [do](stata/ch03.do) | 21/21 ✅ |
| 4 | [Comparison and correlation (management quality and firm size)](ch04_comparison_correlation.py) | [ipynb](notebooks/ch04_comparison_correlation.ipynb) | [do](stata/ch04.do) | 12/12 ✅ |
| 5 | [Generalizing from data (stock-market losses; repeated samples, bootstrap)](ch05_generalizing_from_data.py) | [ipynb](notebooks/ch05_generalizing_from_data.ipynb) | [do](stata/ch05.do) | 6/6 ✅ |
| 6 | [Testing hypotheses (online vs offline prices; stock-market loss)](ch06_testing_hypotheses.py) | [ipynb](notebooks/ch06_testing_hypotheses.ipynb) | [do](stata/ch06.do) | 10/10 ✅ |
| 7 | [Simple regression (hotel prices and distance; OLS simulation)](ch07_simple_regression.py) | [ipynb](notebooks/ch07_simple_regression.ipynb) | [do](stata/ch07.do) | 13/13 ✅ |
| 8 | [Complicated patterns and messy data (hotels; life expectancy and income; measurement error)](ch08_complicated_patterns.py) | [ipynb](notebooks/ch08_complicated_patterns.ipynb) | [do](stata/ch08.do) | 22/22 ✅ |
| 9 | [Generalizing regression results (gender and age differences in earnings; hotels across cities and dates)](ch09_generalizing_results.py) | [ipynb](notebooks/ch09_generalizing_results.ipynb) | [do](stata/ch09.do) | 34/34 ✅ |
| 10 | [Multiple regression (gender gap; hotels)](ch10_multiple_regression.py) | [ipynb](notebooks/ch10_multiple_regression.ipynb) | [do](stata/ch10.do) | 27/27 ✅ |
| 11 | [Probability models: LPM, logit, probit (smoking and health; Australian rainfall)](ch11_probability_models.py) | [ipynb](notebooks/ch11_probability_models.ipynb) | [do](stata/ch11.do) | 29/29 ✅ |
| 12 | [Time series regression (stock returns; electricity and temperature; simulations)](ch12_time_series_regression.py) | [ipynb](notebooks/ch12_time_series_regression.ipynb) | [do](stata/ch12.do) | 19/19 ✅ |
| 13 | [A framework for prediction (used cars)](ch13_framework_for_prediction.py) | [ipynb](notebooks/ch13_framework_for_prediction.ipynb) | [do](stata/ch13.do) | 13/13 ✅ |
| 14 | [Model building for prediction (used cars, log price; Airbnb Hackney)](ch14_model_building_for_prediction.py) | [ipynb](notebooks/ch14_model_building_for_prediction.ipynb) | [do](stata/ch14.do) | 31/31 ✅ |
| 15 | [Regression trees — linear benchmarks only (used cars)](ch15_regression_trees.py) | [ipynb](notebooks/ch15_regression_trees.ipynb) | [do](stata/ch15.do) | 6/6 ✅ |
| 17 | [Probability prediction and classification (firm exit)](ch17_probability_prediction.py) | [ipynb](notebooks/ch17_probability_prediction.ipynb) | [do](stata/ch17.do) | 11/11 ✅ |
| 18 | [Forecasting from time series (swimming pool tickets; Case–Shiller LA)](ch18_forecasting_from_time_series.py) | [ipynb](notebooks/ch18_forecasting_from_time_series.ipynb) | [do](stata/ch18.do) | 7 ✅ · 2 ⚠️ |
| 19 | [A framework for causal analysis (food and health)](ch19_framework_for_causal_analysis.py) | [ipynb](notebooks/ch19_framework_for_causal_analysis.ipynb) | [do](stata/ch19.do) | 7/7 ✅ |
| 20 | [Experiments (working from home; A/B test, power)](ch20_designing_and_analyzing_experiments.py) | [ipynb](notebooks/ch20_designing_and_analyzing_experiments.ipynb) | [do](stata/ch20.do) | 33/33 ✅ |
| 21 | [Regression and matching (founder/family ownership and management quality)](ch21_regression_and_matching_with_observational_data.py) | [ipynb](notebooks/ch21_regression_and_matching_with_observational_data.ipynb) | [do](stata/ch21.do) | 9/9 ✅ |
| 22 | [Difference in differences (AA–US Airways merger and prices)](ch22_difference_in_differences.py) | [ipynb](notebooks/ch22_difference_in_differences.ipynb) | [do](stata/ch22.do) | 22/22 ✅ |
| 23 | [Panel data: FE, FD (immunization and child survival; Asian import demand)](ch23_methods_for_panel_data.py) | [ipynb](notebooks/ch23_methods_for_panel_data.ipynb) | [do](stata/ch23.do) | 25/25 ✅ |
| 24 | [Control groups: event study, synthetic control (football managers; Haiti earthquake)](ch24_appropriate_control_groups_for_panel_data.py) | [ipynb](notebooks/ch24_appropriate_control_groups_for_panel_data.ipynb) | [do](stata/ch24.do) | 18 ✅ · 1 ⚠️ · 5 ❌ |

Chapter 1 (data collection) has no estimates; Chapter 16 (random forests and
boosting on Airbnb London) is not ported: StatsPAI has no random forest or
gradient boosting, and Stata has no built-in one to check against.

**Machine-learning chapters: what is and is not ported.** Only what is
deterministic and can be matched exactly:

| Ch. | Ported | Skipped, and why |
|---:|---|---|
| 13 | OLS models M1–M5, BIC, prediction intervals, 4-fold CV (the authors' `crossfold` replaced by a loop) | — |
| 14 | OLS models and their fit statistics, 5-fold CV, holdout prediction intervals, the LASSO of the R code (`glmnet`, λ = 0.05–1, `sp.glmnet(cv=True, foldid=)` with the shared folds; Stata `lasso` on the same design matrix) (used cars; Airbnb Hackney) | the do-file's `cvlasso` (lassopack), whose penalty comes from its own random inner folds |
| 15 | the sample, the 70/30 split, the three linear benchmarks' test RMSE | CART (`rpart`) and lowess: no StatsPAI estimator, no built-in Stata one |
| 16 | — | random forest, GBM (see above) |
| 17 | OLS and logit X1–X5, marginal effects, 5-fold CV, RMSE, AUC, ROC points, the loss-minimizing threshold, confusion tables | logit LASSO (`glmnet`), classification tree, random forest |
| 18 | OLS with seasonal dummies, ARIMA and VAR forecasts, leave-one-year-out CV, holdout RMSE | `prophet` |

Not covered anywhere: graphs (the numbers behind them are compared),
`describe`, `codebook`, `list`.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `drop if x>100` | `df[df.x <= 100]` | Stata's missing is larger than any number, so `>` keeps it out and `<=` keeps it in; every comparison on a variable with missing values is written to mirror Stata |
| `egen cut(x), at(0(0.1)1)` | `bkfit.cut_at(x, [i/10 ...])` | Stata's numlist steps are exact decimals; `0.1*i` is not, and puts boundary values in the wrong bin |
| `i.x`, `a##b`, `c.x#i.g` | `bkfit.fvdesign` | builds the same dummies and products, drops the same base levels |
| `L.x`, `D.x`, `F.x` under `xtset` | `bkfit.tslag` | the value k periods earlier in the same unit, missing when that period is absent (not the previous row) |
| `xtile`, `centile`, `pctile` | `bkfit.xtile`, `bkfit.stata_pctile` | Stata's definitions of the cut points |
| `areg y x, absorb(c) cluster(c)` | `sp.regress(... + C(c), cluster="c")` | `sp.feols("y ~ x \| c")` follows fixest's small-sample factor, 3.7% smaller SEs (problem B1) |
| `synth ..., nested` | `sp.synth(..., v_method="nested")` | Stata stops at a worse local optimum (pre-2010 RMSPE 0.0843 vs 0.0679) |
| `logit ..., asis` / R `glm` | `sp.logit(..., perfect_prediction="keep")` | keeps quasi-separated dummies, as the authors' R code does |
| `fcast compute` after `var ..., exog()` | recursion on `sp.var(...).params` | `forecast()` takes no exogenous values (problem C1) |
| `regress` with ~800 interaction dummies (Ch. 21) | `sp.regress` on the design with the control dummies doubled | `sp.regress`'s design check compares every 0/1 regressor with every product of two others, cubic in their number (hours here); doubled controls are not 0/1, and the reported coefficient is unchanged (problem D1) |
| `set type double` | float64 throughout | the do-files store every generated variable as double |
| `return` (a variable) | `ret` | `return` cannot appear in a formula |
