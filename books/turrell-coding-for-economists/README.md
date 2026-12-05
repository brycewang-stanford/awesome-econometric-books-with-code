# Arthur Turrell, *Coding for Economists* — in StatsPAI

<img src="cover.jpg" alt="Cover of Coding for Economists" width="180" align="right">

Arthur Turrell, *Coding for Economists* (online at
[aeturrell.github.io/coding-for-economists](https://aeturrell.github.io/coding-for-economists/);
source [github.com/aeturrell/coding-for-economists](https://github.com/aeturrell/coding-for-economists),
MIT, used here at commit `7133319`). It is a guide to doing economics in
Python, and most of it is about programming, data, visualisation and
workflow. The eight chapters whose code produces statistical or
econometric numbers are ported here. Each number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) in place of
pyfixest, statsmodels, arch, pingouin and scikit-learn's linear models,
and checked against Stata 18.

**Parity with Stata: 99 of 102 results identical, 1 close (⚠️), 2
different (❌).** None of the three is a wrong estimate; each is a
convention:

- `sp.spearman`'s p-value uses the t distribution (Stata 17 and earlier,
  SciPy). Stata 18's `spearman` fits a beta distribution to four moments
  (ch02).
- `sp.binscatter(method="binsreg")` chooses the same bins as `binsreg`,
  but it puts an observation equal to a bin edge in the bin below, where
  `binsreg`'s bins are closed on the left. The bin means then differ by
  up to 1.5% (ch05, ❌ and ⚠️).

What is compared:

- t, rank, normality and chi-squared tests, ANOVA and ANCOVA F tests,
  Bonferroni, Holm and Benjamini–Hochberg adjusted p-values, and power;
- OLS with HC2, one-way and two-way clustered standard errors, factor
  variables and formula transforms;
- a two-way fixed-effects regression on one million rows, and IV with
  absorbed effects;
- logit and probit with marginal effects at the means, a mixed model
  with random intercepts and slopes (REML, with BLUPs), and quantile
  regressions at nine quantiles;
- rolling and recursive regressions, and influence measures;
- binned scatter plots, Box–Cox λ and a 16-specification curve;
- cross-correlations, ADF (AIC lag choice) and KPSS tests, a classical
  seasonal decomposition, an unobserved-components model and Granger
  tests;
- the lasso, ridge and elastic net at the book's penalties.

Full report: [`parity/PARITY.md`](parity/PARITY.md). Notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-turrell-coding-for-economists-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-turrell-coding-for-economists-done.md).

## Run it

```bash
pip install statspai jupytext
python tc_data.py                 # downloads and draws the data once (about 70 MB)
python ch03_regression.py         # or open notebooks/ch03_regression.ipynb
```

**Where the data come from.** [`tc_data.py`](tc_data.py) downloads each
data set from a pinned commit into `~/.cache/turrell-coding` (or
`$TURRELL_CACHE`):

- `starwars.csv` from the book's repository;
- `mtcars.csv` from LOST-STATS;
- `iris` from plotly's package data;
- `CigarettesSW`, `dietox`, `lynx` and `sunspot.year` from Rdatasets;
- pingouin's four example files;
- arch's `default` data;
- the New York Times COVID-19 counts.

statsmodels' bundled data sets (`spector`, `engel`, `statecrime`,
`macrodata`) are written to CSV for Stata.

The book draws random numbers with NumPy's generator seeded at 78557.
`tc_data.py` makes those draws once, in the book's order, and saves
them, so that Python and Stata read the same numbers. The draws covered
are:

- the probability and statistics samples;
- the simulated marketplace;
- the exponential sample for Box–Cox;
- scikit-learn's `make_regression` data and its train/test split.

The book draws its one-million-row fixed-effects panel without a seed;
here it gets the seed 78557.

The do-files in [`stata/`](stata/) read the same cache
([`tc_setup.do`](stata/tc_setup.do)). They need `reghdfe`, `ftools`,
`ivreghdfe`, `ivreg2`, `ranktest`, `kpss` and `binsreg` from SSC or the
authors' sites. The book's notebooks are in [`original/`](original/).

## Chapters

Chapter numbers here follow the order of the ported chapters in the
book.

| Ch. | Book chapter | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Probability and random processes](ch01_probability.py) ([book](https://aeturrell.github.io/coding-for-economists/econmt-probability-random.html)) | binomial pmf, moments of normal draws, die frequencies, normal fit by ML | [ipynb](notebooks/ch01_probability.ipynb) | [do](stata/ch01.do) | 5/5 ✅ |
| 2 | [Statistics](ch02_statistics.py) ([book](https://aeturrell.github.io/coding-for-economists/econmt-statistics.html)) | quantile, moments, covariance; one-sample, paired and Welch t tests; Pearson; one-way ANOVA; pairwise t tests with BH (and Bonferroni, Holm) adjustment; ANCOVA; power; Wilcoxon, Mann–Whitney, Spearman, Kruskal–Wallis; chi-squared; Shapiro–Wilk; skewness–kurtosis | [ipynb](notebooks/ch02_statistics.ipynb) | [do](stata/ch02.do) | 21/22 ✅ · 1 ❌ |
| 3 | [Regression](ch03_regression.py) ([book](https://aeturrell.github.io/coding-for-economists/econmt-regression.html)) | OLS, HC2, clustered and two-way clustered SEs; categorical regressors, logs, asinh, polynomials, interactions; two-way HDFE on 1M rows; `sw()`/`csw()`; IV and OLS with state and year effects | [ipynb](notebooks/ch03_regression.ipynb) | [do](stata/ch03.do) | 21/21 ✅ |
| 4 | [Generalised regression models](ch04_generalised_models.py) ([book](https://aeturrell.github.io/coding-for-economists/econmt-generalised-models.html)) | logit, probit, marginal effects at the means; mixed model of pig weights (fixed effects, variance components, BLUPs); quantile regression at 9 quantiles; rolling and recursive OLS | [ipynb](notebooks/ch04_generalised_models.ipynb) | [do](stata/ch04.do) | 22/22 ✅ |
| 5 | [Regression diagnostics](ch05_diagnostics.py) ([book](https://aeturrell.github.io/coding-for-economists/econmt-diagnostics.html)) | OLS, leverage, studentised residuals, Cook's D; log-log fits; binscatter (binsreg); Box–Cox λ; specification curve | [ipynb](notebooks/ch05_diagnostics.ipynb) | [do](stata/ch05.do) | 11/13 ✅ · 1 ⚠️ · 1 ❌ |
| 6 | [Time series](ch06_time_series.py) ([book](https://aeturrell.github.io/coding-for-economists/time-series.html)) | cross-correlogram; Box–Cox λ; ADF (AIC and fixed lags, test regression), KPSS; classical decomposition; unobserved components (smooth trend, weekly seasonal); ETS shown; Granger F and Wald tests | [ipynb](notebooks/ch06_time_series.ipynb) | [do](stata/ch06.do) | 13/13 ✅ |
| 7 | [Forecasting: setting up the environment](ch07_forecasting.py) ([book](https://aeturrell.github.io/coding-for-economists/time-fcasts-env.html)) | a line through the origin fitted in-sample, in- and out-of-sample RMSE | [ipynb](notebooks/ch07_forecasting.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |
| 8 | [Supervised machine learning](ch08_supervised_ml.py) ([book](https://aeturrell.github.io/coding-for-economists/ml-sup.html)) | lasso, ridge and elastic net at fixed penalties, in- and out-of-sample MSE | [ipynb](notebooks/ch08_supervised_ml.ipynb) | [do](stata/ch08.do) | 4/4 ✅ |

**Not ported, and why:**

- **Causal inference** (`econmt-causal-inference`): the book refers its
  readers to Facure's *Causal Inference for the Brave and True*, which is
  ported in this repository as
  [`facure-brave-and-true`](../facure-brave-and-true/).
- **Bayesian inference** (`econmt-bayesian`, `econmt-bayes-bambi`): MCMC
  draws (PyMC, Bambi) cannot be matched number for number.
- **Intro to time series** and **nowcasting** (`time-intro`,
  `time-nowcasting`): the first estimates nothing. The second uses
  real-time FRED-MD vintages and a dynamic factor model that cannot be
  pinned.
- **The quickstarts**: their regressions read live FRED data or columns
  the downloaded files no longer have.
- **Everything else** is programming, data, text, geospatial,
  visualisation, maths, macro-modelling and workflow, with no
  statistical estimate.

Inside the ported chapters, these are left out:

- the comparison of exponential smoothing and STL (shown with `sp.ets`
  and `sp.stl`; Stata has neither), and the unobserved-components model
  with a holiday dummy (the book builds the holidays with workalendar);
- change-point detection with ruptures;
- the chapter's live ONS, FRED and Yahoo Finance series (they change with
  every revision);
- the SVR, Gaussian-process and SVM examples of the machine-learning
  chapter;
- plots (the numbers behind them are checked).

**How the numbers relate to the book's.**

- **pingouin's tests.** Each is replaced by its StatsPAI counterpart,
  which follows Stata. `sp.signrank` and `sp.ranksum` are Stata's
  normal-approximation statistics; the book calls SciPy, with zeros
  dropped and a continuity correction. `sp.sktest` is Stata's skewness–
  kurtosis test, not SciPy's D'Agostino–Pearson `normaltest`. The
  chi-squared statistic has no Yates correction; pingouin's first row has
  one. The book's Welch test asks for `correction="true"`, which current
  pingouin rejects; Welch's test is what the text describes.
- **pyfixest.** StatsPAI's own `feols` reads bare column names only.
  Formula transforms (`C()`, `np.log`) and `vcov="HC2"` are handed to
  pyfixest, which is not a dependency. So models without fixed effects go
  through `sp.regress`, and logs are made as columns for the IV. The
  book's clustering by year in the cigarette models leaves zero standard
  errors (two clusters, with year effects absorbed), so only the
  coefficients are compared.
- **arch.** ADF lags are chosen by AIC over 0–22 (StatsPAI's Schwert
  bound; arch's rounds up to 23). The do-file runs the same search.
  arch's KPSS default bandwidth is the automatic Hobijn–Franses–Ooms
  choice (22 lags; `kpss, auto` gives 1.01). StatsPAI's is the fixed
  ⌊4(T/100)^¼⌋ = 7, which is what is compared.
- **scikit-learn.** The lasso and ridge are the same objectives. For the
  elastic net, `sp.glmnet` follows R's `glmnet`, which scales the outcome
  before penalising, so the book's (α, ρ) are translated into glmnet's
  (λ, α). Stata's `lasso`/`elasticnet` standardise and choose their own
  grids, so the do-file solves the book's objectives in Mata.
- **Granger.** The book's F test (statsmodels' `ssr_ftest`) puts the
  residual variance on *T* − *m* degrees of freedom: `sp.var(se_df="r")`
  passed to `sp.granger_causality`, which is Stata's `var, small dfk`.
  Called on the data, `sp.granger_causality` uses Stata's default divisor
  *T*. Its `chi2` is then `vargranger`'s, and its `F_stat` is
  `vargranger`'s after `var, small`. All three are compared.
- **binsreg.** Stata's `binsreg`, like the Python package, chooses the
  number of bins on a random subsample of about 5,000 rows. The do-file
  sets `randcut(1)` to use all rows, as StatsPAI does.
