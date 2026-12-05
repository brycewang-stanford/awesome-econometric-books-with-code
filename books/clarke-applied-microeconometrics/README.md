# Clarke, *Applied Microeconometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Microeconometrics" width="180" align="right">

Damian Clarke,
[*Applied Microeconometrics*](https://www.damianclarke.net/books/microeconometrics/)
(MIT Press, 2026). The book's website gives the code of every chapter in
Stata, R and Python, and the author publishes every dataset as a GitHub
release. Here each chapter's examples are redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against the author's Stata code, run in Stata 18, one number at a time.

**Parity with Stata: 174 of 223 results match exactly (✅), 5 ⚠️, 19 ❌, 25 Monte Carlo 🎲.** Every ⚠️/❌ has a note in the report; most ❌ are explained (Firpo trimming, non-unique quantile regressions, the near-singular 420-control regression), and Chapter 9's double-selection picks remain open. Compared: coefficients, standard
errors and N of every regression; matching estimates, balance tables and
trimming rules; permutation and bootstrap p-values; event-study
coefficients of five estimators; synthetic-control weights; RD point
estimates, bandwidths and effective samples; kernel densities and local
polynomial fits point by point; quantile treatment effects; marginal
treatment effects with delta-method standard errors; lasso selections.
Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-clarke-applied-microeconometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-clarke-applied-microeconometrics-done.md).
The author's code for every chapter, in all three languages, is in
[`original/`](original/).

## Run it

```bash
pip install statspai jupytext scikit-learn
python cl_data.py                        # downloads the data once (about 300 MB)
python ch04_difference_in_differences.py # or open notebooks/ch04_difference_in_differences.ipynb
```

**Where the data come from.** The author publishes the data as assets of
the release `data-v1` of
[damiancclarke/microeconometrics-data](https://github.com/damiancclarke/microeconometrics-data).
[`cl_data.py`](cl_data.py) downloads the `.dta` files into
`~/.cache/clarke-data` (or `$CLARKE_CACHE`); the do-files in
[`stata/`](stata/) read the same cache. The book reads some files as CSV;
the `.dta` twin holds the same data with Stata's storage types, so both
programs start from identical numbers. Chapter 5's twin-birth examples use
the author's 10% sample of Bhalotra and Clarke's data (the full file is
1.4 GB), so those estimates are not the book's printed ones; the Stata
reference uses the same sample.

**Random numbers.** Stata's and NumPy's generators differ. Every bootstrap,
permutation order and simulated dataset whose result is compared number by
number is drawn once in Python ([`cl_sim.py`](cl_sim.py), the book's seeds)
and saved to `<cache>/sim/`; the do-files read those draws (bootstrap
samples as frequency weights). Run a chapter script before its do-file.
Monte Carlo experiments that each program runs with its own draws
(permutation p-values, `boottest`, `rwolf2`, rejection rates) are compared
within three Monte Carlo standard errors (🎲).

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Experiments](ch02_experiments.py) | balance, regression ATEs, randomisation inference, bootstrap | [ipynb](notebooks/ch02_experiments.ipynb) | [do](stata/ch02.do) | 10 ✅ · 2 🎲 |
| 3 | [Matching and weighting](ch03_matching.py) | propensity scores, common support, IPW, `teffects` matching | [ipynb](notebooks/ch03_matching.ipynb) | [do](stata/ch03.do) | 30 ✅ · 1 ⚠️ |
| 4 | [Difference-in-differences](ch04_difference_in_differences.py) | wild and pairs bootstrap, Bacon and dCDH decompositions, five event-study estimators, synthetic control, SDID | [ipynb](notebooks/ch04_difference_in_differences.ipynb) | [do](stata/ch04.do) | 17 ✅ · 1 ⚠️ · 1 ❌ · 1 🎲 |
| 5 | [Instrumental variables](ch05_instrumental_variables.py) | 2SLS, first stages, twin-birth instruments | [ipynb](notebooks/ch05_instrumental_variables.ipynb) | [do](stata/ch05.do) | 32 ✅ |
| 6 | [Regression discontinuity](ch06_regression_discontinuity.py) | kernels, `lpoly`, `rdrobust`, `rddensity`, bandwidth choices | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 38 ✅ · 3 ❌ |
| 7 | [Multiple hypothesis testing](ch07_multiple_hypothesis_testing.py) | power, Bonferroni/Holm, Romano–Wolf, Anderson/PCA/sum indices, rejection-rate simulations | [ipynb](notebooks/ch07_multiple_hypothesis_testing.ipynb) | [do](stata/ch07.do) | 18 ✅ · 2 ⚠️ · 22 🎲 |
| 8 | [Quantile effects and MTE](ch08_quantile_and_mte.py) | `qreg`/`sqreg`, `ivqte`, Firpo QTE, parametric MTE, PRTE | [ipynb](notebooks/ch08_quantile_and_mte.ipynb) | [do](stata/ch08.do) | 15 ✅ · 1 ⚠️ · 4 ❌ |
| 9 | [Penalised regression](ch09_machine_learning.py) | lasso at Stata's grid penalty, plug-in lasso, PDS, `dsregress`, DML by hand | [ipynb](notebooks/ch09_machine_learning.ipynb) | [do](stata/ch09.do) | 14 ✅ · 11 ❌ |

**Conventions worth knowing.**

- Stata stores `gen`, `predict` and `egen` results as floats; the scripts
  round the same variables to float (`clfit.f32`) so that later steps
  start from the same numbers.
- `ivregress` without `small` makes no small-sample correction; the IV
  calls use `sp.ivreg(..., small=False)` to match.
- Stata's `epanechnikov` kernel (the default of `kdensity` and `lpoly`) has
  unit variance; StatsPAI's has support ±1 (Stata's `epan2`). The scripts
  use StatsPAI's kernel with √5 times Stata's bandwidth, which is the same
  smooth. `kdensity, n(#)` evaluates from the minimum minus the bandwidth
  to the maximum plus the bandwidth.
- The book's `sort pscore` (Chapter 3) is unstable when scores tie; the
  do-file sorts stably and says so.

Not covered:

- Chapter 1 (no code) and the R- and Python-only parts of the website.
- `lprobust` (extrapolating RD effects away from the cut-off, Chapter 8)
  and `mtefe` (Chapter 8): StatsPAI has no counterpart.
- `cate` and the H2O SHAP plots (Chapter 9): Stata 19 only.
- The cross-validated lasso and elastic net, and `xporegress`, of Chapter 9:
  their folds come from Stata's random-number generator. StatsPAI's ridge
  is shown without comparison; its cross-validated lasso did not finish in
  10 minutes on the 171 controls and is not run.
- The book's loop over 1–20 outcomes in Chapter 7 (a million regressions):
  run in Python only, and plotted.
