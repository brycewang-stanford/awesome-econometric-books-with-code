# Becketti, *Introduction to Time Series Using Stata* (revised edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of Introduction to Time Series Using Stata" width="180" align="right">

Sean Becketti, *Introduction to Time Series Using Stata*, revised edition
(Stata Press, 2020). The author's do-files, chapter by chapter, are re-run
with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 385 of 391 results identical, 5
within 1e-2, 1 differs (explained below). Two residual tests of a VECM are
checked against R, because Stata's depend on rows outside the sample.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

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
| 4 | [A first pass at forecasting](ch04_first_forecasts.py) | forecast-1, -1a, -2b; HW of gdp-1, -4 | [ipynb](notebooks/ch04_first_forecasts.ipynb) | [do](stata/ch04.do) | 16 ✅ · 2 ⚠️ · 1 ❌ |
| 5 | [Autocorrelated disturbances](ch05_autocorrelated_disturbances.py) | ar1-1, ar1-mdl1..3 | [ipynb](notebooks/ch05_autocorrelated_disturbances.ipynb) | [do](stata/ch05.do) | 39/39 ✅ |
| 6 | [Univariate time-series models](ch06_univariate_models.py) | bj-1, gdp-1..4 | [ipynb](notebooks/ch06_univariate_models.ipynb) | [do](stata/ch06.do) | 36/36 ✅ |
| 7 | [Modeling time-series volatility](ch07_volatility.py) | garch-1..3 | [ipynb](notebooks/ch07_volatility.ipynb) | [do](stata/ch07.do) | 28/28 ✅ |
| 8 | [Vector autoregressions](ch08_vector_autoregressions.py) | var-1..9, fig95 | [ipynb](notebooks/ch08_vector_autoregressions.ipynb) | [do](stata/ch08.do) | 78/78 ✅ |
| 9 | [Models of nonstationary time series](ch09_cointegration.py) | coint-1..4 | [ipynb](notebooks/ch09_cointegration.ipynb) | [do](stata/ch09.do) | 136/136 ✅ (2 against [R](r/ch09.R)) |

The Holt–Winters forecasts of `gdp-1.do` and `gdp-4.do` (Chapter 6) sit
with the other smoothers in Chapter 4. `extra.do` is marked "DON'T RERUN"
by the author (it rebuilds the data sets from sources that are no longer
online) and is left out.

What the differences are:

- ⚠️ `sec3_3_cycle_default`, `sec3_3_gdp_ewma_alpha`,
  `sec3_3_lgdp_ewma_alpha`, `sec4_3_gdp1_parms`, `sec4_3_gdp4_parms`:
  smoothing coefficients that Stata chooses by optimisation (`tssmooth
  exponential` without `parms()`, `tssmooth hwinters`). The criterion is
  flat near the optimum (α ≈ 0.9998 to 1); Stata's search stops on its
  tolerance, and the sum of squared errors here is no larger.
- ❌ `sec4_2_backtest_parms`: the seasonal Holt–Winters back-test of
  `forecast-2b.do`, whose β sits at its bound of 0. `sp.tssmooth` reaches
  β = 0 (sum of squares 0.0261661); Stata searches on a logit scale,
  cannot reach the bound and stops at β = 6.5e-6 (0.0261664; 6.1e-6 with
  tighter tolerances or another start), so α and γ differ by about 5e-4; the 500-week forecasts
  (`sec4_2_backtest`) match.
`sec7_3_egarch3` (and its Wald test `sec7_3_egarch3_test`), the
ARMA(2,1)-EGARCH model with three lags, has a kinked likelihood: with its
default difference steps Stata's OPG standard errors are up to 1.6e-3 off.
The do-file takes the last Newton steps from Stata's own estimates with
smaller difference steps ([`stata/tsfine.ado`](stata/tsfine.ado)).

Two results use an R reference ([`r/ch09.R`](r/ch09.R)) instead of Stata:

- `sec9_4_veclmar`, `sec9_4_vecnorm`: the residual tests of the final VECM,
  which has no lagged differences (`lags(1)`). **Stata's tests depend on
  rows outside the estimation sample**: the same model gives a `veclmar`
  χ² of 3.47, 7.63 or 7.17 at lag 1, and a `vecnorm` Jarque–Bera χ² of
  1.85, 1.75 or 1.58 for the first equation, when the data start in
  1990q1, 1990q2 or 1990q3. The R script applies the Stata manual's
  formulas to the residuals of the VECM and gives StatsPAI's numbers (12.56
  and 5.61). For the `lags(3)` models Stata and StatsPAI agree
  (`sec9_4_veclmar_rtrend3`, `sec9_4_pc_vecnorm`), and the R code gives
  Stata's `veclmar` there too.

Not covered: the 3RSSH smoother (`sp.tssmooth` has no splitting step);
the Taylor-rule SVAR on the quarters after 2002q1 (`var-8.do`; Stata's
constrained VAR does not converge there, so there is no reference); the
dynamic in-sample forecasts (`fcast compute, dynamic()`) of the
constrained `coint-3.do` model and the standard errors of β with
restrictions on α only (`sp.vec` returns NaN); the book's `varbench`
command (`var-3.do`). Graphs (`tsline`, `ac`, `pac`, `irf graph`, `fcast
graph`, `xcorr` plots) are not reproduced.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `tssmooth hwinters` (`gdp-1.do` only) | [`bk_smooth.hwinters`](bk_smooth.py) | the sum of squared errors has two local minima in β; Stata stops at β ≈ 0.295, `sp.tssmooth` finds the lower one at β ≈ 0.019 (0.025507 vs 0.025925); every other `tssmooth` call is `sp.tssmooth` |
| `arima`, `arch` | `sp.arima`, `sp.garch(..., vce="opg")`; Stata run with `technique(nr)` and tight tolerances | Stata's default convergence stops about 1e-4 short of the maximum |
| `arima` `sigma` | `sqrt(sigma2)`, se by the delta method | StatsPAI reports the variance |
| `predict, stdp` and `fcast compute, dynamic()` after `var` and `vec` | from the estimated coefficients | `sp.var` and `sp.vec` forecast only from the end of the sample |
| `arch ...` with ARCH/GARCH terms | `sp.garch(..., constraints="positive_variance")` for the MA and ARMA means | Stata does not keep the coefficients non-negative (`alpha3` of the MA(2)-ARCH(3) model is negative) |
| `xcorr y x` | `sp.xcorr(y, x)` with the lag sign reversed | StatsPAI's lag k is Stata's lag −k |
| `irf create` / `fcast compute` after `vec` | `sigma_df="unbiased"` | Stata uses the residual covariance with divisor T − d after `vec` |
| `vec, lags(p)`, `vecrank, lags(p)` | `lags=p - 1` | StatsPAI counts lagged differences |
| `svar ..., aeq(A) varconst()` | `sp.svar(sp.var(..., constraints=), A=, B=np.eye(K))` | with `A=` alone `sp.svar` leaves the diagonal of B free; Stata's `aeq()` alone fixes B = I |
| `nl` with parameters `rho`, `alpha` | named `<name>__cons` | the parity tool drops terms called `rho` / `alpha` |
| `generate` (float storage), `generate int` | `f32`, `np.trunc`, overflow above 32,740 to missing | Stata stores new variables as floats unless `double` is asked for |
