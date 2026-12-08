# Ramírez-Hassan, *Introduction to Bayesian Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Introduction to Bayesian Econometrics" width="180" align="right">

Andrés Ramírez-Hassan, *Introduction to Bayesian Econometrics: A GUIded
Toolkit using R* (online book, CC BY-NC-SA 4.0).
<https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/>
The R code printed in the book is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 74 results: 59 identical (✅), 13 posterior means within Monte Carlo error (🎲), 1 within 1e-3 (⚠️), 1 differs (❌, Stata's sampler, explained below).** Closed forms (conjugate posteriors,
marginal likelihoods, Bayes factors, BMA by enumeration) and the
maximum-likelihood/OLS anchors are compared exactly; MCMC posterior means
are compared within Monte Carlo error (🎲: the difference is below three
Monte Carlo standard errors of the difference) and never counted as
identical. Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-ramirez-hassan-bayesian-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-ramirez-hassan-bayesian-econometrics-done.md).

## Run it

```bash
pip install statspai jupytext
python bst_data.py             # downloads the book's data once into ~/.cache/bst-data
python ch06_univariate.py      # or open notebooks/ch06_univariate.ipynb
```

The chapter scripts need only the downloaded data. For the Stata reference
runs in [`stata/`](stata/), first `python bhfit.py`: it writes the
simulated data sets (drawn with NumPy, fixed seeds) and the spline basis
and bootstrap weights as CSV files to `~/.cache/bst-data/sim`, so Stata
reads exactly the numbers Python uses (`$BST_CACHE` moves the cache).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Basic formal concepts](ch01_basics.py) | [ipynb](notebooks/ch01_basics.ipynb) | [do](stata/ch01.do) | 3/3 ✅ |
| 2 | [Bayesian and frequentist approaches](ch02_concepts.py) | [ipynb](notebooks/ch02_concepts.ipynb) | [do](stata/ch02.do) | 2/2 ✅ |
| 3 | [Conjugate families](ch03_conjugate.py) | [ipynb](notebooks/ch03_conjugate.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [Simulation methods](ch04_simulation.py) | [ipynb](notebooks/ch04_simulation.ipynb) | [do](stata/ch04.do) | 1/1 ✅ |
| 6 | [Univariate models](ch06_univariate.py) | [ipynb](notebooks/ch06_univariate.ipynb) | [do](stata/ch06.do) | 13 ✅ · 6 🎲 · 1 ❌ |
| 7 | [Multivariate models](ch07_multivariate.py) | [ipynb](notebooks/ch07_multivariate.ipynb) | [do](stata/ch07.do) | 12 ✅ · 2 🎲 |
| 8 | [Time series models](ch08_time_series.py) | [ipynb](notebooks/ch08_time_series.ipynb) | [do](stata/ch08.do) | 9/9 ✅ |
| 9 | [Longitudinal/panel data models](ch09_longitudinal.py) | [ipynb](notebooks/ch09_longitudinal.ipynb) | [do](stata/ch09.do) | 4 ✅ · 2 🎲 |
| 10 | [Bayesian model averaging](ch10_bma.py) | [ipynb](notebooks/ch10_bma.ipynb) | [do](stata/ch10.do) | 2 ✅ · 1 ⚠️ |
| 11 | [Semi-parametric and non-parametric models](ch11_semiparametric.py) | [ipynb](notebooks/ch11_semiparametric.ipynb) | [do](stata/ch11.do) | 2 ✅ · 1 🎲 |
| 12 | [Machine learning](ch12_ml.py) | [ipynb](notebooks/ch12_ml.ipynb) | — | shown only |
| 13 | [Causal inference](ch13_causal.py) | [ipynb](notebooks/ch13_causal.ipynb) | [do](stata/ch13.do) | 6 ✅ · 2 🎲 |
| 14 | [Approximate Bayesian methods](ch14_approximate.py) | [ipynb](notebooks/ch14_approximate.ipynb) | — | shown only |

Chapter 5 is the book's GUI chapter and has no code.

What the differences are:

- ❌ `ex6_6` (Bayesian ordered probit, §6.6): not evidence about StatsPAI.
  Stata's `bayes: oprobit` mixes very slowly here (efficiency 0.0015 in
  50,000 draws), and its cut-point prior cannot be the book's (bayesm and
  StatsPAI put N(0, 1) on the log distances between cut points; Stata's
  prior is on the cut points, flat here). The largest gap is 8.7 Monte
  Carlo standard errors; the maximum-likelihood fit (coefficients and cut
  points) matches ✅.
- ⚠️ `ex10_2_enum`: BMA by enumeration under a g-prior. Posterior means,
  inclusion probabilities and the slopes' posterior standard deviations
  agree to 1e-11; the intercept's posterior standard deviation differs by
  3.6e-4 (relative) from `bmaregress` — a degrees-of-freedom convention
  for the intercept under its flat prior (notes, B1).

**Where the Stata reference is not a built-in `bayes:` command.** Stata's
adaptive Metropolis–Hastings did not mix well enough for a Monte Carlo
comparison in four places (efficiencies 0.001–0.003): the probit of §6.3,
the SUR system of §7.2, the IV model of §13.4 and the random-intercept
model of §9.1. There the Stata side runs the book's own Gibbs sampler
written in Mata ([`stata/bh_gibbs.do`](stata/bh_gibbs.do); SUR inline in
[`stata/ch07.do`](stata/ch07.do)), with Monte Carlo standard errors by
batch means. The other 🎲 examples use `bayes:` (`regress` with `gibbs`,
`logit`, `nbreg`, `tobit`, `mepoisson`) or `bayesmh`.

**Decisions taken in this port** (not in the book):

- Simulated data are redrawn with NumPy and fixed seeds
  ([`bhfit.py`](bhfit.py)): R's `set.seed` streams cannot be reproduced,
  so the estimates on simulated data differ from the book's printed ones.
  §7.3's Monte Carlo study (100 samples) is one sample here.
- MCMC chains are 10,000 draws after 2000 burn-in on the StatsPAI side
  (the book varies: 5000–60,000); Stata's MH runs use 50,000 after 10,000.
- §1.2 and §3.2.1 fit empirical-Bayes hyperparameters by `optim`; both
  marginal likelihoods increase without bound as the prior collapses on
  the sample mean/proportions, so there is no maximum to compare. §1.3
  takes R's stopping point as a given input; §3.2 uses the Dirichlet
  fitted to the bookmakers' odds (the book's `alpha0_odds`).
- MCMCpack priors are mapped explicitly: `B0` is a precision, `c0`/`d0`
  are halved (σ² ~ IG(c0/2, d0/2)), Stata's `igamma()` takes the halved
  values. §13.3's improper flat prior is N(0, 10¹²) on both sides.
- §11.2's spline basis has the distinct interior 5% quantiles of age as
  knots (R's `bs()` in the book repeats the boundary knots); the basis is
  built once in Python and read by Stata.
- §8.2 compares observed-information standard errors (`vce="oim"`):
  Stata's `arima` reports OIM after `technique(nr)`.
- Parameters that `tools/compare.py` would skip by name (`rho`, `sigma`,
  `athrho`, `lnsigma`) are exported as `rho_errors`, `sigma_e`,
  `athrho_e`, `lnsigma_e`.

**Not covered** (no StatsPAI counterpart unless stated; see the notes on
StatsPAI):

- §3.2.1 tangency portfolio (live Yahoo prices via `quantmod`); the Monty
  Hall simulation of §1.1; plots throughout.
- Ch. 4: the samplers themselves (Gibbs, MH, HMC by hand, importance
  sampling, particle filter, Geweke's checks) — StatsPAI has no sampler
  for user-written models; only the exact change-point posterior is
  compared, and the Gibbs sampler is run in NumPy.
- §6.5 Bayesian multinomial logit with alternative-specific attributes
  (`bayes_regress(model="mlogit")` takes case-specific regressors only);
  §6.9 Bayesian quantile regression (StatsPAI runs it; Stata's `bayes:`
  has no `qreg`).
- §7.4 Bayesian multivariate probit (`sp.bayes_mvprobit` runs; no Stata
  counterpart); §7.1 conjugate multivariate regression is NumPy/Mata, not
  StatsPAI.
- §8.1 DLM (`sp.dlm` runs; Stata's `sspace` cannot multiply a state by
  data); §8.2 Bayesian ARMA and §8.3 stochastic volatility (StatsPAI runs
  them; `sp.stochvol` takes no regressors); §8.4 Bayesian VARs (`sp.bvar`
  has only a fixed-Σ Minnesota prior).
- §9.1 panel with Student-t errors; §9.2 hierarchical logit (StatsPAI runs
  a short chain; `bayes: melogit` with 18,394 random effects was not run);
  the observation-level error of MCMCpack's `MCMChlogit`/`MCMChpoisson`.
- §10.2 `bicreg` and MC³ and §10.3 `bic.glm` (StatsPAI runs them; Stata
  has no BIC-based BMA); §10.4 Gelfand–Dey and Chib estimates (the
  analytic values they approximate are compared).
- §11.1 Bayesian finite and Dirichlet-process mixtures (`sp.bayes_mixture`
  runs).
- Ch. 12 Bayesian LASSO, SSVS, BART, Gaussian processes (StatsPAI runs
  them; no Stata counterpart); consensus Monte Carlo and SGLD (§12.5).
- §13.2, 13.5, 13.6, 13.8, 13.10 (RCT, synthetic DID, fuzzy RD, BETEL,
  doubly robust Bayes), §13.7 Bayesian sample selection, §13.9 general-Bayes
  IV quantile regression.
- Ch. 14: ABC runs with `sp.mcmc.abc` (shown); INLA and variational Bayes
  (§14.2) are not covered.

## Data

```bash
pip install -r ../../requirements.txt
python bst_data.py      # downloads the data once into ~/.cache/bst-data
```

```python
from bst_data import read, names
df = read("1ValueFootballPlayers")
```

The chapters read their data straight from the author's GitHub repository
[BEsmarter-consultancy/BSTApp](https://github.com/BEsmarter-consultancy/BSTApp)
(`besmarter/BSTApp` redirects there). [`bst_data.py`](bst_data.py) downloads
the same files at a fixed commit (`349106c`, 21 April 2026): 27 real data
sets from `DataApp/`, 30 simulated templates from `DataSim/` and the Antioquia
shapefile, 9.6 MB in all. The name of a data set is its file name without
`.csv`.

Real data sets (`DataApp/`) and the sections that use them (in the printed code or
through the GUI):

| Data set | Used in | Rows × cols |
|---|---|---|
| `1ValueFootballPlayers` | §6.1, 6.8, 6.9 | 335 × 13 |
| `2HealthMed` | §6.3, 6.6 | 12,975 × 22 |
| `3Fishing` | §6.4 | 1,182 × 10 |
| `4Institutions` | §7.1 | 64 × 7 |
| `5Institutions`, `6Institutions` | §7.2, 7.6 | 64 × 9, 64 × 6 |
| `7HealthMed` | §7.4 | 25,950 × 9 |
| `8PublicCap` | §9.1 | 816 × 8 |
| `9VisitDoc` | §9.2 | 32,837 × 20 |
| `10ExportDiversificationHHI`, `11…`, `12…Instr` | §10.2, 10.6 | 104 × 37, 22, 16 |
| `13InternetMed`, `14ValueFootballPlayers` | §10.6 | 5,000 × 19, 335 × 27 |
| `15Fertil2` | not named in the book | 1,781 × 20 |
| `16INTDEF` | §8.1, 8.2 | 49 × 4 |
| `17ExcRate` | §8.6 | 524 × 4 |
| `19ExchangeRateCOPUSD` | §10.6 | 227 × 17 |
| `18USAfiscal` | §8.4 | 306 × 5 |
| `401k` | §13.3, 13.4, 13.9 | 9,915 × 45 |
| `Conflict` | §13.7 | 130 × 37 |
| `DataOddsLIVvsMAN` | §4.2 | 24 × 4 |
| `ExchangeRate` | §14.1 | 524 × 4 |
| `MarijuanaColombia` | §11.1, 11.2 | 1,156 × 11 |
| `MiningDataCarlin` | §5.1, 5.4 | 112 × 2 |
| `Utilities` | §4.3, 7.2 | 2,103 × 15 |
| `UtilitiesSURapp` | not named in the book | 1,574 × 30 |
| `antioquia` | §14.2 (attribute table of the shapefile) | 124 × 57 |

The 30 `DataSim/` templates (`11SimNormalmodel` … `54SimPoissonBMA`) are
the simulated data sets of the GUI, one for each model; the scripts that
simulate them are in `original/BSTApp/DataSim/`. `python bst_data.py` lists
all of them with their sizes.

## Original code

[`original/`](original/) holds 118 files:

- `chapters/`: the R code printed in the online book, one file per web page
  that has code (51 pages, from §2.4 to §14.2).
- `BSTApp/`: the author's BEsmarter GUI (a Shiny app, GPL-3) that the
  chapters use, and the scripts in `BSTApp/DataSim/` that simulate its
  template data sets.

## Gaps

- The book loads the data from the repository's moving `master` branch; the
  module uses a fixed commit instead, so a later change by the author will
  not show up here until `COMMIT` is moved.
- `read("antioquia")` returns only the attribute table. The polygons are in
  `path("antioquia.shp")` and need a GIS reader such as geopandas, which is
  not among this repository's requirements.
- Some sections simulate their data inside the code (no file to download).
