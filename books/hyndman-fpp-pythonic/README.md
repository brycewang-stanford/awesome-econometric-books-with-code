# Hyndman, Athanasopoulos, Garza, Challu, Mergenthaler & Olivares, *Forecasting: Principles and Practice, the Pythonic Way* — in StatsPAI

<img src="cover.jpg" alt="Cover of Forecasting: Principles and Practice, the Pythonic Way" width="180" align="right">

Rob J Hyndman, George Athanasopoulos, Azul Garza, Cristian Challu, Max
Mergenthaler and Kin G. Olivares, *Forecasting: Principles and Practice,
the Pythonic Way* (OTexts, 2025; <https://otexts.com/fpppy/>). This is the
Python edition of FPP3: its code uses Nixtla's `statsforecast`,
`utilsforecast` and `mlforecast` with `statsmodels`. The book's code
([`original/`](original/), taken from the online chapters) is re-run,
example by example, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 119 results compared — 118 identical, 1 within 1e-2 (a forecast-variance convention, explained below), none differs.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python fp_data.py            # downloads the book's data once
python ch05_toolbox.py       # or open notebooks/ch05_toolbox.ipynb
```

**Where the data come from.** The book ships its data as one archive,
`fpppy_data.zip` (<https://otexts.com/fpppy/data/fpppy_data.zip>).
[`fp_data.py`](fp_data.py) downloads it once into `~/.cache/fpppy-data` (or
`$FPPPY_CACHE`), checks its SHA-256 and reads the CSV files.

Each chapter script also writes the series of every example to
`<cache>/csv/`, and the do-files in [`stata/`](stata/) read them from
there. So run a chapter's Python script before its do-file. Stata itself
is not needed to run the scripts.

**How the Stata side is built.** Stata has no exponential smoothing
state-space model, no Guerrero λ, and no one-line forecast benchmarks with
FPP's interval formulas. Book-local helpers code them in Mata:

- [`pbench.ado`](stata/pbench.ado): mean, naïve, seasonal naïve and drift
  forecasts with the residual standard deviations of FPP Table 5.2, plus
  Box–Cox back-transformation and bias adjustment;
- [`pacc.ado`](stata/pacc.ado): RMSE, MAE, MAPE and MASE;
- [`pets.ado`](stata/pets.ado): the ETS likelihood of Hyndman et al.
  (2008), maximised by Nelder–Mead within the bounds statsforecast uses;
- [`parfc.ado`](stata/parfc.ado): ARIMA forecast standard errors from the
  ψ-weights of the fitted model.

ARIMA models are fitted with `arima`, using two starting points and
Newton–Raphson with tight tolerances (`fparima` in
[`fp_setup.do`](stata/fp_setup.do)). Where the book uses `AutoARIMA`,
`sp.arima(auto=True)` picks the same orders as the book, and those fixed
orders are compared.

## Chapters

| Ch. | Topic | Sections | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Time series graphics](ch02_graphics.py) | §2.1, 2.8, 2.9 | [ipynb](notebooks/ch02_graphics.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 3 | [Time series decomposition](ch03_decomposition.py) | §3.1, 3.3, 3.4 (STL run-only) | [ipynb](notebooks/ch03_decomposition.ipynb) | [do](stata/ch03.do) | 7/7 ✅ |
| 4 | [Time series features](ch04_features.py) | §4.2, 4.3 (STL features run-only) | [ipynb](notebooks/ch04_features.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 5 | [The forecaster's toolbox](ch05_toolbox.py) | §5.1, 5.2, 5.4–5.6, 5.8–5.10 | [ipynb](notebooks/ch05_toolbox.ipynb) | [do](stata/ch05.do) | 25/25 ✅ |
| 7 | [Time series regression models](ch07_regression.py) | §7.1, 7.3–7.7 | [ipynb](notebooks/ch07_regression.ipynb) | [do](stata/ch07.do) | 17/17 ✅ |
| 8 | [Exponential smoothing](ch08_exponential_smoothing.py) | §8.1–8.3, 8.6 | [ipynb](notebooks/ch08_exponential_smoothing.ipynb) | [do](stata/ch08.do) | 7/7 ✅ |
| 9 | [ARIMA models](ch09_arima.py) | §9.1, 9.7, 9.9, 9.10 | [ipynb](notebooks/ch09_arima.ipynb) | [do](stata/ch09.do) | 27 ✅ · 1 ⚠️ |
| 10 | [Dynamic regression models](ch10_dynamic_regression.py) | §10.2–10.6 | [ipynb](notebooks/ch10_dynamic_regression.ipynb) | [do](stata/ch10.do) | 25/25 ✅ |
| 12 | [Advanced methods: VAR](ch12_advanced.py) | §12.3 | [ipynb](notebooks/ch12_advanced.ipynb) | [do](stata/ch12.do) | 4/4 ✅ |

What the differences are:

- ⚠️ `sec9_10_cement_fc`: **a convention, not an error**. For
  ARIMA(1,0,1)(2,1,1)₄ with a drift, the estimates and point forecasts
  agree. StatsPAI's forecast standard errors are 0.08–0.14% larger than the
  do-file's σ·(Σψ²)^½ (h = 1: 102.868 against σ = 102.720). StatsPAI gives
  the exact finite-sample mean squared error of the Kalman filter, which
  with a seasonal MA near −0.9 and 80 observations has not yet settled to
  σ²; R's `predict.Arima` is above σ too. The ψ-weight formula is the
  large-sample one.

Where the Stata reference is not the default run:

- **`arima` stops at a local maximum** for ARIMA(3,0,3)(0,1,1)₁₂ on H02
  (log likelihood 252.198 against 252.954), for three of the training-sample
  refits, and for the K = 3 Fourier model with ARIMA(2,1,4) errors (408.44
  against 412.36). The do-files also start these from 20 to 100 random
  points and keep the best fit ([`arimams.ado`](stata/arimams.ado)), which
  is then `sp.arima`'s (`sec9_9_h02_aicc`, `sec9_9_h02_rmse`,
  `sec10_5_cafe_k3`).
- For ARIMA(3,0,1)(0,1,2)₁₂ on H02 the direct Newton–Raphson run does not
  converge and ends at an explosive AR part (largest eigenvalue 1.023). The
  do-file takes the stationary solution, reached from `arima`'s own BHHH
  estimates, for the AICc as well as for the estimates.
- Twice Stata's `arima` converges to a non-invertible twin of the MA part:
  the leisure-employment seasonal MA and the electricity-demand MA(2). The
  twin has the same likelihood. The do-files flip those roots back and
  polish the fit, and the results then agree.

**Not covered.**

- Chapter 1 (introduction) and Chapter 6 (judgmental forecasting) have no
  computations.
- Chapter 11 (hierarchical forecasting) reconciles `AutoETS` base forecasts
  of hundreds of tourism and prison series. Stata has no counterpart, and
  the reconciliation is not ported yet.
- Chapter 13 (practical issues) is not ported yet.
- The rest of Chapter 12 (MSTL, Prophet, neural networks, bootstrapping
  and bagging) has no Stata counterpart, or is random.
- Within chapters:
  - the bootstrapped intervals, the CRPS, and the www-usage
    cross-validation are left out;
  - STL and its features are shown run-only.

  Each chapter script says what it leaves out, and why.
