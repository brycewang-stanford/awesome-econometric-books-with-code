# Sargent and Stachurski, *QuantEcon Lectures* — in StatsPAI

<img src="cover.jpg" alt="QuantEcon logo" width="180" align="right">

Thomas J. Sargent and John Stachurski, *QuantEcon Lectures*: *A First Course in
Quantitative Economics with Python* (<https://intro.quantecon.org/>) and *Intermediate
Quantitative Economics with Python* (<https://python.quantecon.org/>), online, CC BY-SA 4.0.
The series is mostly economic modelling; the lectures that **estimate something** from data
(or filter simulated data with a known model) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata (StatsPAI 1.51.1): 40 of 40 results identical (✅).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python qel_data.py                 # downloads the data once; writes CSV copies for Stata
python ch03_ols.py                 # or open notebooks/ch03_ols.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch03.do`, after
`python qel_data.py`); they `use` the cached `.dta` files and read the CSV copies in
`~/.cache/qel-data/csv` (or `$QEL_CACHE/csv`).

## Chapters

The lectures have no numbers; each script is one lecture, numbered here in the order below.
Sources: `QuantEcon/lecture-python-intro` at commit `7646400` and
`QuantEcon/lecture-python.myst` at commit `a837f34` (the `.md` files are in
[`original/`](original/)); data: `QuantEcon/data-lectures` at commit `43f32e0`.

| Ch. | Lecture (series) | Topic | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | Simple Linear Regression Model (intro) | [OLS by formula and `sp.regress`](ch01_simple_regression.py) | [ipynb](notebooks/ch01_simple_regression.ipynb) | [do](stata/ch01.do) | 4/4 ✅ |
| 2 | Maximum Likelihood Estimation (intro) | [Poisson, normal and gamma MLE](ch02_mle_intro.py) | [ipynb](notebooks/ch02_mle_intro.ipynb) | [do](stata/ch02.do) | 5/5 ✅ |
| 3 | Linear Regression in Python (intermediate) | [AJR (2001): OLS, 2SLS, Wu–Hausman](ch03_ols.py) | [ipynb](notebooks/ch03_ols.ipynb) | [do](stata/ch03.do) | 11/11 ✅ |
| 4 | Maximum Likelihood Estimation (intermediate) | [Poisson regression (Treisman 2016), probit](ch04_mle.py) | [ipynb](notebooks/ch04_mle.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | Hansen and Singleton (1982) (intermediate) | [Two-step GMM of the Euler equation](ch05_gmm.py) | [ipynb](notebooks/ch05_gmm.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | A First Look at the Kalman Filter (intermediate) | [Kalman filter with known matrices](ch06_kalman.py) | [ipynb](notebooks/ch06_kalman.ipynb) | [do](stata/ch06.do) | 4/4 ✅ |

Each script names, at its top, the lecture code it follows, the StatsPAI function and the Stata
command, and what it leaves out.

**How the numbers compare with the lectures.**

- Ch. 3: linearmodels' `IV2SLS(cov_type='unadjusted')` divides σ̂² by n: `sp.ivreg(...,
  small=False)` and `ivregress 2sls` without `small` (the default of `sp.ivreg` is the n − k
  version).
- Ch. 4: the billionaire regressions use statsmodels' HC0 sandwich (`sp.poisson(robust="hc0")`);
  Stata's `vce(robust)` is HC0 × N/(N − 1), and the do-file removes that factor.
- Ch. 5: the lecture's own two-step code minimises with bounds, grid starts and a 1e-8 ridge on
  S; StatsPAI and Stata solve the same two-step problem from (γ, β) = (1, 0.99) without them.
  Two variances are compared: the lecture's (D′S(b̂₂)⁻¹D)⁻¹/T (`sp.gmm` default, Mata in Stata)
  and Stata `gmm`'s own `vce(robust)` (`sp.gmm(sandwich_weight="estimation")`). Hansen's J is
  compared with `estat overid`, which uses the weight of the final round, as `sp.gmm` does; the
  lecture's J (with S re-estimated at b̂₂) differs from it at order 1/T (1.77 against 1.71 for
  NLAG 1) and is not compared.
- Ch. 6: nothing is estimated; the filter runs with the lecture's matrices and prior. Stata's
  `sspace` cannot start the filter from a given prior, so the reference is the Kalman recursion
  in Mata. The observations are drawn once with NumPy (`qel_data.kalman_draws`), not by
  QuantEcon's `LinearStateSpace.simulate`, so the plotted paths differ from the lecture's.

## Not covered

- **Modelling lectures** (dynamic programming, equilibrium models, Markov chains, learning,
  linear algebra, simulation of model dynamics, …): they solve or simulate models and estimate
  nothing a regression package does.
- Lectures that estimate with tools StatsPAI and Stata do not share: the Bayesian AR(1) lectures
  (`ar1_bayes`, `ar1_turningpts`: PyMC/NumPyro with uniform and half-normal priors), the
  likelihood-ratio and specification-test lectures (closed-form theory on simulated draws).
- `fitting_distributions` (moment fits, Q-Q plots and KS statistics of several distributions):
  not ported. Its ML fits could be checked as Ch. 2's gamma fit is, with `sp.mle` (StatsPAI
  1.48.0) against Stata's `mlexp`.
- Within the ported lectures: the simulation study and HAC variant of Hansen–Singleton, the
  Monte Carlo sampling distributions of the intro MLE lecture, the Amazon-return fits (Yahoo
  Finance data through `yfinance`, not pinned), and all plots.

## Data

```bash
python qel_data.py      # downloads the data once into ~/.cache/qel-data
```

```python
from qel_data import read
df4 = read("maketable4")     # AJR (2001), Table 4 data
```

| Name | File (QuantEcon/data-lectures) | Used in |
|---|---|---|
| `life_expectancy` | `life-expectancy-vs-gdp-per-capita.csv` (Our World in Data) | Ch. 1 |
| `epl_match_goals`, `us_adult_heights`, `ames_house_prices` | `epl_match_goals.csv`, `us_adult_heights.csv`, `ames_house_prices.csv` | Ch. 2 |
| `maketable1`, `maketable2`, `maketable4` | AJR's `.dta` files | Ch. 3 |
| `fp` | Treisman (2016), `fp.dta` | Ch. 4 |
| `hansen_singleton_1982` | `hansen_singleton_1982_data.csv` (FRED, Ken French library) | Ch. 5 |

All files are public and downloaded from a fixed commit of `QuantEcon/data-lectures`; nothing
needs a login or a manual download.
