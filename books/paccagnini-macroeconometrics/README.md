# Paccagnini, *Macroeconometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Macroeconometrics" width="180" align="right">

Alessia Paccagnini, *Macroeconometrics* (De Gruyter, 2026). The author's
Python companion code, chapter by chapter, is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.64.0): all 183 results identical.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python pa_data.py                 # downloads the book's data once
python ch04_structural_var.py     # or open notebooks/ch04_structural_var.ipynb
```

**Where the data come from.** The author publishes the code and data of
every empirical example at
<https://github.com/AlessiaPaccagnini/Macroeconometrics_book>.
[`pa_data.py`](pa_data.py) downloads the files from a fixed commit
(`955886402cac`) into `~/.cache/paccagnini-data` (or `$PACCAGNINI_CACHE`)
and writes the CSV copies the do-files in [`stata/`](stata/) read: the
simulated series of Chapter 1, FRED-QD (vintage 2026-01), FRED-MD (vintage
2025-12), the author's FRED files of real GDP, the GDP deflator and the
funds rate, the Romer–Romer shocks, the Chicago Fed NFCI and the simulated
GVAR panel. No live API is called. The author's code (Python, R and
MATLAB) is kept unchanged in [`original/`](original/).

**Simulations.** Chapter 1's spurious regression draws two random walks with
the book's own seed search; the draws are written to
`~/.cache/paccagnini-data/sim/` and read by the Stata run, so run
`ch01_univariate_time_series.py` before `stata/ch01.do`.

## Chapters

| Ch. | Topic | Book code | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [ARIMA, cointegration, GARCH](ch01_univariate_time_series.py) | example1_arima, example2_cointegration, example3_garch | [ipynb](notebooks/ch01_univariate_time_series.ipynb) | [do](stata/ch01.do) | 40/40 ✅ |
| 2 | [VAR models](ch02_var.py) | all_examples_VAR | [ipynb](notebooks/ch02_var.ipynb) | [do](stata/ch02.do) | 19/19 ✅ |
| 3 | [Local projections vs VARs](ch03_local_projections.py) | jorda_lp_figure | [ipynb](notebooks/ch03_local_projections.ipynb) | [do](stata/ch03.do) | 12/12 ✅ |
| 4 | [Cholesky and proxy SVARs](ch04_structural_var.py) | example1_Cholesky_VAR, example2_proxy_svar | [ipynb](notebooks/ch04_structural_var.ipynb) | [do](stata/ch04.do) | 18/18 ✅ |
| 5 | [Minnesota BVAR](ch05_bayesian_var.py) | example_bvar_minnesota | [ipynb](notebooks/ch05_bayesian_var.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | [Business-cycle facts (Table 6.1)](ch06_business_cycle_facts.py) | chapter6_dsge_companion, Section 1 | [ipynb](notebooks/ch06_business_cycle_facts.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [RW, VAR and BVAR forecasts](ch07_forecasting.py) | empirical_example_forecasting_comparison | [ipynb](notebooks/ch07_forecasting.ipynb) | [do](stata/ch07.do) | 9/9 ✅ |
| 8 | [FAVAR](ch08_favar.py) | empirical_example_high_dimensionality | [ipynb](notebooks/ch08_favar.ipynb) | [do](stata/ch08.do) | 22/22 ✅ |
| 9 | [ML forecasting: the linear benchmark](ch09_ml_forecasting.py) | empirical_example_ML_forecasting | [ipynb](notebooks/ch09_ml_forecasting.ipynb) | [do](stata/ch09.do) | 2/2 ✅ |
| 10 | [Threshold VAR](ch10_nonlinear_var.py) | Chapter10_empirical_examples_nonlinearities_corrected, Approach 3 | [ipynb](notebooks/ch10_nonlinear_var.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Unrestricted MIDAS](ch11_midas.py) | empirical_example_midas_final_portable | [ipynb](notebooks/ch11_midas.ipynb) | [do](stata/ch11.do) | 2/2 ✅ |
| 12 | [Growth-at-risk](ch12_growth_at_risk.py) | empircal_example_gar_final_portable | [ipynb](notebooks/ch12_growth_at_risk.ipynb) | [do](stata/ch12.do) | 11/11 ✅ |
| 13 | [Global VAR country models](ch13_global_var.py) | empirical_example_GlobalVAR | [ipynb](notebooks/ch13_global_var.ipynb) | [do](stata/ch13.do) | 31/31 ✅ |

Many results are whole vectors (an impulse response over 20–48 horizons,
a VAR equation, a table of forecast statistics), so the 183 results hold
about 2,700 numbers.

## What is not ported, and why

- **Random draws.** Bootstrap bands (Chapters 3, 4, 8), the Normal–inverse-
  Wishart posterior draws of the BVAR (Chapter 5), the Gibbs samplers of the
  TVP-VAR-SV and the Markov-switching VAR (Chapter 10), the random forest
  (Chapter 9), the sup-LM bootstrap $p$-value and generalised impulse
  responses of the threshold VAR (Chapter 10) and the GVAR bootstrap
  (Chapter 13). The deterministic parts around them are compared.
- **DSGE (Chapter 6, Sections 2–3).** A textbook New Keynesian model solved
  by Blanchard–Kahn, and the priors and posteriors of the Smets–Wouters
  model drawn from the published Table 6.4. Neither is an estimation that
  StatsPAI or Stata performs.
- **Penalised regressions (Chapter 9).** `LassoCV`, `RidgeCV` and
  `ElasticNetCV` depend on scikit-learn's penalty grids, coordinate descent
  and folds; no Stata or StatsPAI command reproduces them.
- **Nonlinear models with no counterpart.** The smooth-transition VAR
  (Chapter 10), MIDAS with Beta and exponential-Almon weights and the
  mixed-frequency VAR (Chapter 11), the stacked GVAR's generalised
  responses and the Panel VAR (Chapter 13, whose data are simulated inside
  the script). StatsPAI 1.48.0 added `sp.tvar`, `sp.midas` and
  `sp.panel_var`, but they are not the book's estimators: `sp.tvar`
  searches the threshold over the observed values (the book uses a grid of
  100 points), Stata 18 has no MIDAS command to check `sp.midas` against,
  and `sp.panel_var` is a GMM panel VAR where the book uses a
  within-transformation OLS.
- **Figure scripts** (`Codes_Figures/`: simulated ARMA paths, spurious-
  regression Monte Carlo, prior densities, MCMC convergence plots, the
  Chapter 7 fan-chart companion) draw pictures of simulated processes.

## Where the book's code was not followed

Each is explained in the notebook concerned.

- Chapter 8's `rolling_forecasts` puts only the latest observation into the
  VAR(12) state and leaves lags 2–12 at zero; the forecasts here are the
  VAR's own, so the RMSEs and Clark–West statistics differ from the book's.
- Chapter 2's `coint_johansen(det_order=1)` detrends the data first, which
  is none of Johansen's five cases; the trace and maximum-eigenvalue tests
  are reported for Stata's `trend(constant)` and `trend(rtrend)`.
- Chapter 12's standard errors: statsmodels' kernel sandwich has no
  StatsPAI or Stata counterpart, so Stata's default (iid) standard errors
  are compared; the coefficients are the book's.
