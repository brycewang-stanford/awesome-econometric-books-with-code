# Stock and Watson, *Introduction to Econometrics* (4th ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of Introduction to Econometrics" width="180" align="right">

James H. Stock and Mark W. Watson, *Introduction to Econometrics*, 4th
edition (Pearson, 2019). The authors' replication programs (Stata do-files;
RATS for Chapter 15) and data are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: all 287 results identical.** Compared: coefficients,
standard errors, N, R² and adjusted R², F and χ² tests, t tests with their
group statistics, predicted probabilities, percentiles, pseudo out-of-sample
forecast errors, information criteria and the QLR break statistic. Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-stock-watson-introduction-to-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-stock-watson-introduction-to-econometrics-done.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python sw_data.py                         # downloads the data once (about 14 MB)
python ch10_panel_data.py                 # or open notebooks/ch10_panel_data.ipynb
```

**Where the data come from.** The authors publish data and programs on
[Mark Watson's page](https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html).
That site does not accept automated downloads, so
[`sw_data.py`](sw_data.py) fetches the Internet Archive's copy of the same
`SW_4E_Replication_Data.zip` (snapshot of June 2023) into
`~/.cache/sw4e-data` (or `$SW4_CACHE`). You can also download the zip in a
browser and unpack it to `<cache>/SW_4E_Replication_Data/`. The do-files in
[`stata/`](stata/) read the same cache.

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Review of probability](ch02_probability.py) | boxes: the 2015 earnings distribution; the worst days of the Dow | [ipynb](notebooks/ch02_probability.ipynb) | [do](stata/ch02.do) | 17/17 ✅ |
| 3 | [Review of statistics](ch03_statistics.py) | Table 3.1, the gender gap | [ipynb](notebooks/ch03_statistics.ipynb) | [do](stata/ch03.do) | 3/3 ✅ |
| 4 | [Linear regression with one regressor](ch04_regression_one_regressor.py) | Table 4.1, equation 4.11 | [ipynb](notebooks/ch04_regression_one_regressor.ipynb) | [do](stata/ch04.do) | 23/23 ✅ |
| 5 | [Hypothesis tests and confidence intervals](ch05_hypothesis_tests.py) | equations 5.8, 5.18; the value of education | [ipynb](notebooks/ch05_hypothesis_tests.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | [Multiple regression](ch06_multiple_regression.py) | Table 6.1, equations 6.11–6.12, CPS exercises | [ipynb](notebooks/ch06_multiple_regression.ipynb) | [do](stata/ch06.do) | 16/16 ✅ |
| 7 | [Tests in multiple regression](ch07_hypothesis_tests_multiple.py) | equations 7.5–7.15, Table 7.1 | [ipynb](notebooks/ch07_hypothesis_tests_multiple.ipynb) | [do](stata/ch07.do) | 30/30 ✅ |
| 9 | [Assessing studies](ch09_assessing_studies.py) | Tables 9.1–9.2 (Massachusetts), California nonlinear effects | [ipynb](notebooks/ch09_assessing_studies.ipynb) | [do](stata/ch09.do) | 28/28 ✅ |
| 10 | [Panel data](ch10_panel_data.py) | equations 10.2–10.21, Table 10.1 | [ipynb](notebooks/ch10_panel_data.ipynb) | [do](stata/ch10.do) | 34/34 ✅ |
| 11 | [Binary dependent variables](ch11_binary_dependent_variable.py) | equations 11.1–11.10, Tables 11.1–11.2 | [ipynb](notebooks/ch11_binary_dependent_variable.ipynb) | [do](stata/ch11.do) | 35/35 ✅ |
| 12 | [Instrumental variables](ch12_instrumental_variables.py) | equations 12.9–12.16, Table 12.1, J test | [ipynb](notebooks/ch12_instrumental_variables.ipynb) | [do](stata/ch12.do) | 17/17 ✅ |
| 13 | [Experiments and quasi-experiments](ch13_experiments.py) | Tables 13.1–13.2 (Project STAR) | [ipynb](notebooks/ch13_experiments.ipynb) | [do](stata/ch13.do) | 22/22 ✅ |
| 15 | [Time series regression and forecasting](ch15_time_series.py) | AR and ADL models, forecasts, BIC/AIC, Dickey–Fuller, QLR, "Can You Beat the Market?" | [ipynb](notebooks/ch15_time_series.ipynb) | [do](stata/ch15.do) | 53/53 ✅ |

The Stata reference runs agree with the authors' own logs where both report
a number (for example the QLR statistic of 6.47456 and the coefficients of
the RATS output of Chapter 15).

Not covered:

- **No replication program from the authors:** Chapters 1, 8, 14 and 16–19.
  (The data archive has files for Chapters 8 and 14, but no program.)
- Graphs other than the ones drawn in the notebooks, and the MATLAB figure
  of Chapter 15 (Figure 15.2d).

## Where the StatsPAI code needed care

| Stata / RATS | StatsPAI | Why |
|---|---|---|
| RATS `linreg(robust)` | `sp.regress(..., robust="hc0")` | RATS applies no N/(N−K) correction; the do-file rescales Stata's matrix the same way (`stata/hc0.ado`) |
| `ivreg y x2 (x1 = z), r` | `sp.iv("y ~ x2 + (x1 ~ z)", robust="hc1", small=True)` | the old `ivreg` uses small-sample statistics; StatsPAI lists the instrumented variable last |
| `areg y x, absorb(state)`, `e(r2_a)` | `sp.regress("y ~ x + C(state)").r2_adj` | the "overall" adjusted R² of Table 10.1 |
| `pctile ..., nq(20)` | `swfit.stata_pctile` | `sp.sumstats` offers a fixed list of percentiles only; the rule is Stata's, computed with integer arithmetic |
| `estat sbsingle` / the RATS QLR loop | `sp.structural_break(method="sup-f", break_vars=[...], vce="hc1")` | the same statistic, with only the intercept and the spread lags allowed to break |
| `gen` (float storage) | `.astype("float32")` | powers and ratios are rounded to float in the authors' programs, which matters in the cubic regressions |
| `jailcom = (jaild + comserd) > 0` | missing treated as larger than any number | Stata's rule for comparisons with missing values |
