# Shumway & Stoffer, *Time Series Analysis and Its Applications: With R Examples* (5th ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of Time Series Analysis and Its Applications" width="180" align="right">

Robert H. Shumway and David S. Stoffer, *Time Series Analysis and Its
Applications: With R Examples*, 5th edition (Springer, 2025). The authors'
R code ([`textRcode.md`](original/textRcode.md), from
[nickpoison/tsa5](https://github.com/nickpoison/tsa5)) is re-run, example
by example, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): all 109 results identical (✅).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai pyreadr jupytext
python ss_data.py            # downloads the astsa data once
python ch03_arima.py         # or open notebooks/ch03_arima.ipynb
```

**Where the data come from.** Every data set of the book ships with the
authors' R package [astsa](https://github.com/nickpoison/astsa).
[`ss_data.py`](ss_data.py) downloads the package source (version 2.5.11,
pinned to a commit) once into `~/.cache/shumway-stoffer-data` (or
`$SS_CACHE`) and reads its `.rda` files with `pyreadr`. `pyreadr` drops the
time attributes of an R `ts`, so `ss_data.py` restores R's `time(x)` from a
table of start dates and frequencies. `python ss_data.py` also writes the
series as CSV files for the Stata reference runs in [`stata/`](stata/),
which read the same cache. R itself is not needed.

**Simulations.** Where the book draws random numbers (Examples 1.27, 1.30,
2.11, 3.7, 6.5, 6.6 and Property 1.2), NumPy draws them with fixed seeds and
writes them to `~/.cache/shumway-stoffer-data/sim/`, and the do-files read
the same draws. So run a chapter's Python script before its do-file. The
numbers differ from the book's, which come from R's generator.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Characteristics of time series](ch01_characteristics.py) | 1.26–1.30, Property 1.2 | [ipynb](notebooks/ch01_characteristics.ipynb) | [do](stata/ch01.do) | 9/9 ✅ |
| 2 | [Regression and exploratory data analysis](ch02_regression_eda.py) | 2.1–2.7, 2.10–2.14, 2.17 | [ipynb](notebooks/ch02_regression_eda.ipynb) | [do](stata/ch02.do) | 23/23 ✅ |
| 3 | [ARIMA models](ch03_arima.py) | 3.7, 3.8, 3.11, 3.12, 3.15, 3.17, 3.27, 3.30, 3.32, 3.38–3.41, 3.43, 3.45 | [ipynb](notebooks/ch03_arima.ipynb) | [do](stata/ch03.do) | 28/28 ✅ |
| 4 | [Spectral analysis and filtering](ch04_spectral.py) | 4.2, 4.5, 4.12, 4.15, 4.16, 4.18, 4.19, 4.21, 4.22, 4.25, 4.28 | [ipynb](notebooks/ch04_spectral.ipynb) | [do](stata/ch04.do) | 16/16 ✅ |
| 5 | [Additional time domain topics](ch05_additional_time_domain.py) | §5.1, 5.1–5.5, 5.7, 5.9–5.11 | [ipynb](notebooks/ch05_additional_time_domain.ipynb) | [do](stata/ch05.do) | 25/25 ✅ |
| 6 | [State space models](ch06_state_space.py) | 6.5, 6.6, 6.13, 6.19 | [ipynb](notebooks/ch06_state_space.ipynb) | [do](stata/ch06.do) | 8/8 ✅ |

There are no differences left. The GARCH standard errors of Examples 5.5
and 5.7 (ω of order 1e-5 to 1e-6), which StatsPAI 1.47.0 got wrong, agree
in 1.48.0 on the raw returns and on the returns in percent. In `ex3_38`,
Stata's `tssmooth exponential` stops its search for α 8e-5 (relative) short
of the minimiser of the one-step sum of squares that `sp.tssmooth` finds,
within the ✅ limit.

How the Stata side is set up:

- **`arima` tolerances.** The do-files use Newton–Raphson with tight
  tolerances (`$tight` in [`ss_setup.do`](stata/ss_setup.do)). From
  Stata's own starting values this goes to the noninvertible MA root in
  Examples 3.39 and 3.45, so there it starts from the default optimizer's
  solution.
- **`mswitch` start.** From its default start, `mswitch` stops at a
  lower local maximum in Example 6.19. It is started near the maximum that
  `sp.mswitch`'s multistart finds.
- **Spectra.** Stata's `pergram` neither detrends, tapers, pads nor
  smooths, so the spectra of Chapters 4 and 5 are checked against a Mata
  port of astsa's `mvspec` ([`ss_mvspec.do`](stata/ss_mvspec.do)).
- **Kalman filter.** The filter and smoother of Example 6.5 are checked
  against the recursions written out in Mata.
- **ψ-weights, theoretical ACFs.** Stata has no command for them. The
  do-file fits `arima` to a dummy series with every ARMA coefficient fixed
  by `constraint` and reads the ψ-weights from `irf`; π-weights, ACF and
  PACF follow in Mata ([`parmaw.ado`](stata/parmaw.ado)). Where a
  theoretical PACF is zero, both sides return rounding noise, and those lags
  are left out.
- **Coherence.** Stata has no cross-spectrum: the squared coherence of
  Example 4.25 is checked against the Mata port of `mvspec`, extended to
  two series (and to the flat Daniell kernel for Example 4.16).

Not covered:

- **Pictures and Chapter 7.** Examples that only draw a picture, and the
  whole of Chapter 7 (statistical methods in the frequency domain).
- **Models fitted with `optim` or EM over astsa's `Kfilter`.** These use
  fixed initial states and bounds (Examples 6.7–6.11, 6.14, 6.15, 6.22),
  and include the bootstrap and MCMC examples (3.36, 6.24 on).
- **No StatsPAI function**: smoothing splines (2.16); `LagReg` and
  `SigExtract` (4.28–4.29); the VARMA fit of `marima` (5.12); hidden Markov
  models (6.17–6.18).
- **No Stata counterpart**: the lowess trends of 2.15 run with
  `sp.lowess(convention="r")` but are not compared (Stata's `lowess` has no
  robustness iterations); the Whittle likelihood of 5.3
  (`sp.arfima(method="whittle")`); the Keenan and Tsay tests of 5.6
  (`sp.keenan_test`, `sp.tsay_test`; the book also detrends with R's
  lowess); APARCH (5.8): `sp.garch(model="aparch")` fits it, but Stata's
  `arch, aparch` does not maximise the likelihood of its own predicted
  variances, so it is no reference; the multivariate portmanteau
  `serial.test(type="PT.adjusted")` of 5.11 (`VARResult.portmanteau(adjusted=True)`;
  Stata has no multivariate portmanteau, so the LM test is compared
  instead).
- **Book values from a different detrending.** The book's
  `mvspec(..., lowess=TRUE)` detrends with lowess. StatsPAI and the
  do-files remove a straight line, so Examples 4.15, 4.16, 4.18, 4.19 and
  4.22 show `mvspec(x)`'s (and `spec.ic(x)`'s) numbers.

## Files

| File | What it is |
|---|---|
| `ss_data.py` | downloads astsa, restores R's time index, writes CSVs for Stata |
| `ssfit.py` | wraps results (ACF, CCF, ARIMA) for the comparison |
| `chNN_*.py` | the chapters, as jupytext percent scripts |
| `notebooks/` | the same chapters, executed |
| `stata/` | the Stata 18 reference runs and their helper programs |
| `parity/` | the Stata results and the parity report |
| `original/` | the authors' R code and README (tsa5, pinned commit) |
