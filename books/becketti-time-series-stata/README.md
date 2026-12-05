# Becketti, *Introduction to Time Series Using Stata* (revised edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of Introduction to Time Series Using Stata" width="180" align="right">

Sean Becketti, *Introduction to Time Series Using Stata*, revised edition
(Stata Press, 2020). The author's do-files, chapter by chapter, are re-run
with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 329 of 335 results identical, 4 within 1e-2, 2 differ
(each one explained; one is a StatsPAI difference).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-becketti-time-series-stata-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-becketti-time-series-stata-done.md).

## Run it

```bash
pip install statspai jupytext
python bk_data.py                       # downloads the book's data once
python ch08_vector_autoregressions.py   # or open notebooks/ch08_vector_autoregressions.ipynb
```

**Where the data come from.** Stata Press publishes the book's data sets
and do-files at <https://www.stata-press.com/data/itsus1r/>; Chapter 1 also
uses Stata's `auto` data from <https://www.stata-press.com/data/r18/>.
[`bk_data.py`](bk_data.py) downloads them once into `~/.cache/becketti-data`
(or `$BECKETTI_CACHE`). Stata dates are kept as Stata stores them (days,
months or quarters since 1960). The reference runs in [`stata/`](stata/)
read the same cache. The author's do-files and his `varbench` and `qroots`
commands are kept unchanged in [`original/`](original/).

**Simulations.** The do-files draw random numbers with Stata's generator
(`set seed`). Here the draws are made once with NumPy (fixed seeds), written
to `~/.cache/becketti-data/sim/`, and read by the Stata reference runs, so
both programs work on the same numbers; run a chapter's Python script before
its do-file. The book's own simulated trend and cycle (`filter-3.do`) ship
with the data and are used as they are.

## Chapters

| Ch. | Topic | Do-files | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Just enough Stata](ch01_just_enough_stata.py) | juststata-1, -2, -3, -5 | [ipynb](notebooks/ch01_just_enough_stata.ipynb) | [do](stata/ch01.do) | 14/14 ✅ |
| 2 | [Just enough statistics](ch02_just_enough_statistics.py) | juststata-4 | [ipynb](notebooks/ch02_just_enough_statistics.ipynb) | [do](stata/ch02.do) | 16/16 ✅ |
| 3 | [Filtering time-series data](ch03_filtering.py) | filter-1, -3, -4 | [ipynb](notebooks/ch03_filtering.ipynb) | [do](stata/ch03.do) | 22 ✅ · 3 ⚠️ |
| 4 | [A first pass at forecasting](ch04_first_forecasts.py) | forecast-1, -1a; HW of gdp-1, -4 | [ipynb](notebooks/ch04_first_forecasts.ipynb) | [do](stata/ch04.do) | 13 ✅ · 1 ⚠️ |
| 5 | [Autocorrelated disturbances](ch05_autocorrelated_disturbances.py) | ar1-1, ar1-mdl1..3 | [ipynb](notebooks/ch05_autocorrelated_disturbances.ipynb) | [do](stata/ch05.do) | 39/39 ✅ |
| 6 | [Univariate time-series models](ch06_univariate_models.py) | bj-1, gdp-1..4 | [ipynb](notebooks/ch06_univariate_models.ipynb) | [do](stata/ch06.do) | 36/36 ✅ |
| 7 | [Modeling time-series volatility](ch07_volatility.py) | garch-1..3 | [ipynb](notebooks/ch07_volatility.ipynb) | [do](stata/ch07.do) | 16/16 ✅ |
| 8 | [Vector autoregressions](ch08_vector_autoregressions.py) | var-1..9, fig95 | [ipynb](notebooks/ch08_vector_autoregressions.ipynb) | [do](stata/ch08.do) | 71/71 ✅ |
| 9 | [Models of nonstationary time series](ch09_cointegration.py) | coint-1..4 | [ipynb](notebooks/ch09_cointegration.ipynb) | [do](stata/ch09.do) | 102 ✅ · 2 ❌ |

The Holt–Winters forecasts of `gdp-1.do` and `gdp-4.do` (Chapter 6) sit
with the other smoothers in Chapter 4. `extra.do` is marked "DON'T RERUN"
by the author (it rebuilds the data sets from sources that are no longer
online) and is left out.

What the differences are:

- ⚠️ `sec3_3_cycle_default`, `sec3_3_gdp_ewma_alpha`,
  `sec3_3_lgdp_ewma_alpha`, `sec4_3_gdp1_parms`: smoothing coefficients that
  Stata chooses by optimisation (`tssmooth exponential` without
  `parms()`, `tssmooth hwinters`). The criterion is flat near the optimum
  (α ≈ 0.9998 to 1); Stata's search stops on its tolerance, and the sum of
  squared errors here is no larger. `tssmooth hwinters` is run with tight
  tolerances, which brings the Holt–Winters coefficients to within 2e-4.
- ❌ `sec9_1_dfgls`: `dfgls, maxlag(4)` runs the 3-, 2- and 1-lag tests on
  the sample of the 4-lag test; `sp.unitroot` runs each lag on all the
  observations it allows. The 4-lag row (`sec9_1_dfgls_max`) matches.
- ❌ `sec9_4_veclmar`: **StatsPAI difference** — for the final VECM, which
  has no lagged differences (`lags(1)`), `.lm_test()` gives 12.56 and 9.23
  where `veclmar` gives 3.47 and 7.66; for the `lags(3)` model the two
  agree (`sec9_4_veclmar_rtrend3`).

Not covered (no StatsPAI counterpart, listed in the notes on StatsPAI):
ARCH/GARCH/EGARCH models with an MA or ARMA mean equation (`arch ...,
ma(1 2)` in `garch-2.do`, all the models of `garch-3.do` after
`arima(2,0,1)`); SVARs with constraints on the VAR coefficients
(`svar ..., varconst()`, `var-6.do`, `var-8.do`); VECMs with constraints on
α and β (`vec ..., aconstraints() bconstraints()`, `coint-2.do`,
`coint-3.do`) and the diagnostics, IRFs and forecasts `coint-3.do` runs on
that model; `vecnorm`; `vecrank, ic`; the 3RSSH
smoother; the seasonal Holt–Winters smoother of `forecast-2b.do`
(`tssmooth shwinters`); the book's `varbench` command (`var-3.do`). Graphs
(`tsline`, `ac`, `pac`, `irf graph`, `fcast graph`, `xcorr` plots) are not
reproduced.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `tssmooth nl`, `ma`, `exponential`, `dexponential`, `hwinters` | [`bk_smooth.py`](bk_smooth.py) | no `tssmooth` in StatsPAI; `sp.ets` estimates the initial states instead of using Stata's start-up rules |
| `runtest` | by hand (NumPy) | no StatsPAI function |
| `arima`, `arch` | `sp.arima`, `sp.garch(..., vce="opg")`; Stata run with `technique(nr)` and tight tolerances | Stata's default convergence stops about 1e-4 short of the maximum |
| `arima` `sigma` | `sqrt(sigma2)`, se by the delta method | StatsPAI reports the variance |
| `predict, structural` / `dynamic()` / `t0()` after `arima`; `predict, stdp` and `fcast compute, dynamic()` after `var` | from the estimated coefficients | `sp.arima` and `sp.var` forecast only from the end of the sample |
| `ivregress gmm, wmatrix(hac bartlett 1)` | `sp.gmm(..., vcov="hac", hac_bandwidth=2)` | `sp.iv` has no HAC weight matrix; `hac_bandwidth` counts lags + 1 |
| `ivregress liml` | `sp.iv(..., method="liml", small=False)` | `sp.liml` always applies the small-sample correction |
| `dfuller, drift` p-value | Student's t | `sp.unitroot` has no `drift` option |
| `xcorr y x` | `sp.xcorr(y, x)` with the lag sign reversed | StatsPAI's lag k is Stata's lag −k |
| `var ..., exog(taylor)` with `taylor` missing in the first quarter | a placeholder in the unused first row | `sp.var` drops a row with a missing exogenous variable before building the lags, losing one observation |
| `irf create` / `fcast compute` after `vec` | `sigma_df="unbiased"` | Stata uses the residual covariance with divisor T − d after `vec` |
| joint Wald test of the VECM trends / constants | from the standard errors and `sigma_ml` | `sp.vec` returns no coefficient covariance matrix |
| `vec, lags(p)`, `vecrank, lags(p)` | `lags=p - 1` | StatsPAI counts lagged differences |
| `nl` with parameters `rho`, `alpha` | named `<name>__cons` | the parity tool drops terms called `rho` / `alpha` |
| `generate` (float storage), `generate int` | `f32`, `np.trunc`, overflow above 32,740 to missing | Stata stores new variables as floats unless `double` is asked for |
