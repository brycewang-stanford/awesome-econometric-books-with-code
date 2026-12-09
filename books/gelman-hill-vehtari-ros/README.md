# Gelman, Hill & Vehtari, *Regression and Other Stories* — in StatsPAI

<img src="cover.jpg" alt="Cover of Regression and Other Stories" width="180" align="right">

Andrew Gelman, Jennifer Hill and Aki Vehtari, *Regression and Other Stories*
(Cambridge University Press, 2020).
<https://avehtari.github.io/ROS-Examples/>
The authors' R examples (repository
[avehtari/ROS-Examples](https://github.com/avehtari/ROS-Examples)) for the
regression chapters, 6–22, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 80 of 85 results identical, 5 MCMC posteriors within Monte Carlo error (🎲), none differ.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).
🎲 marks MCMC output: posterior means of StatsPAI and Stata agree within
three Monte Carlo standard errors of their difference, with the same data,
model and prior on both sides.

## Run it

```bash
pip install statspai jupytext
python ros_data.py               # downloads the data once, writes CSV copies for Stata
python ch10_multiple_predictors.py   # or open notebooks/ch10_multiple_predictors.ipynb
```

The Stata reference runs are in [`stata/`](stata/): run `python ros_data.py`
first, then `do chNN.do` from `stata/`.

## Chapters

Result ids are `sec<chapter>_<k>_<name>`, with `k` the order of the example
within the chapter (not the book's section number).

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 6 | [Background on regression modeling (earnings, Pearson–Lee heights)](ch06_background.py) | [ipynb](notebooks/ch06_background.ipynb) | [do](stata/ch06.do) | 3/3 ✅ |
| 7 | [Linear regression with a single predictor (elections and the economy)](ch07_single_predictor.py) | [ipynb](notebooks/ch07_single_predictor.ipynb) | [do](stata/ch07.do) | 1 ✅ · 1 🎲 |
| 8 | [Fitting regression models (σ̂, MLE, log likelihood)](ch08_fitting.py) | [ipynb](notebooks/ch08_fitting.ipynb) | [do](stata/ch08.do) | 1/1 ✅ |
| 9 | [Prediction and Bayesian inference (prediction, informative prior)](ch09_prediction.py) | [ipynb](notebooks/ch09_prediction.ipynb) | [do](stata/ch09.do) | 2 ✅ · 1 🎲 |
| 10 | [Linear regression with multiple predictors (KidIQ, weight, Congress, beauty)](ch10_multiple_predictors.py) | [ipynb](notebooks/ch10_multiple_predictors.ipynb) | [do](stata/ch10.do) | 9 ✅ · 1 🎲 |
| 11 | [Assumptions, diagnostics, model evaluation](ch11_diagnostics.py) | [ipynb](notebooks/ch11_diagnostics.ipynb) | [do](stata/ch11.do) | 4/4 ✅ |
| 12 | [Transformations (centring, logs, mesquite)](ch12_transformations.py) | [ipynb](notebooks/ch12_transformations.ipynb) | [do](stata/ch12.do) | 11/11 ✅ |
| 13 | [Logistic regression (NES 1992, wells)](ch13_logistic.py) | [ipynb](notebooks/ch13_logistic.ipynb) | [do](stata/ch13.do) | 4 ✅ · 1 🎲 |
| 14 | [Working with logistic regression (wells: interactions, centring, logs)](ch14_logistic_working.py) | [ipynb](notebooks/ch14_logistic_working.ipynb) | [do](stata/ch14.do) | 8/8 ✅ |
| 15 | [Other GLMs (roaches NB and Poisson, storable votes, two-part earnings)](ch15_glm.py) | [ipynb](notebooks/ch15_glm.ipynb) | [do](stata/ch15.do) | 5 ✅ · 1 🎲 |
| 19 | [Regression on the treatment variable (Electric Company)](ch19_treatment_regression.py) | [ipynb](notebooks/ch19_treatment_regression.ipynb) | [do](stata/ch19.do) | 9/9 ✅ |
| 20 | [Observational comparison within the experiment (supplement vs replace)](ch20_observational.py) | [ipynb](notebooks/ch20_observational.ipynb) | [do](stata/ch20.do) | 8/8 ✅ |
| 21 | [Instrumental variables (Sesame Street), regression discontinuity (Chile schools)](ch21_advanced_causal.py) | [ipynb](notebooks/ch21_advanced_causal.ipynb) | [do](stata/ch21.do) | 12/12 ✅ |
| 22 | [Golf putting: grouped and expanded logistic regression, the geometry-based model](ch22_advanced_regression.py) | [ipynb](notebooks/ch22_advanced_regression.ipynb) | [do](stata/ch22.do) | 3/3 ✅ |

Chapters 16–18 (design and sample size, poststratification and imputation,
randomized experiments) are simulation studies or descriptive and have no
regression example that both programs can reproduce; see *Not covered*.

## Decisions and differences

- **`stan_glm` and least squares.** The book fits nearly every model with
  rstanarm's `stan_glm` under its default weakly informative priors and
  prints posterior medians. With these sample sizes the medians equal the
  least-squares or maximum likelihood estimates to the printed digits (the
  book says so, and shows `lm`/`glm` or `algorithm = "optimizing"` fits
  alongside), so each model is compared as least squares / maximum
  likelihood, which both programs compute exactly.
- **MCMC under explicit priors.** rstanarm's defaults are set on centred
  predictors and scaled by sd(y)/sd(x), with an exponential prior on σ;
  Stata's `bayes:` cannot express them. Five models are fitted by MCMC on
  both sides under the same explicit prior instead (normal priors on the
  coefficients; σ² ~ IG(0.01, 0.01) for the linear models): elections and
  growth (Ch. 7), the sex-ratio example with the book's informative priors
  (Ch. 9), KidIQ (Ch. 10), wells logit (Ch. 13) and the roaches Poisson
  (Ch. 15). StatsPAI's `bayes_regress` (Gibbs or mode-based Metropolis) and
  Stata's adaptive Metropolis–Hastings agree within three MCSEs on every
  posterior mean (largest ratio 2.54, the five-point sex-ratio data). Stata's
  `igamma(a, b)` is IG with shape a and scale b; StatsPAI's
  `sigma2_prior=(a0, d0)` is IG(a0/2, d0/2).
- **The geometry-based golf model** (`golf_trig.stan`, Ch. 22) has one
  parameter and a flat prior, so its posterior median sits next to the
  maximum likelihood estimate; that is compared: `sp.mle` with the
  binomial log likelihood against Stata's `mlexp` (σ = 0.02665).
- **Term order.** StatsPAI (patsy) lists categorical terms before numeric
  ones whatever the formula order, so the do-files put `i.var` first; Stata
  lists the endogenous regressor first in `ivregress`, so the Chapter 21
  script reorders the StatsPAI terms by name.
- **Negative binomial dispersion.** rstanarm reports the reciprocal
  dispersion φ; Stata and StatsPAI report α = 1/φ. ln α, its standard error
  and the log likelihood are compared.

## Not covered

- Chapters 1–5 (introduction, data, probability, simulation) and the
  appendix: no regressions.
- rstanarm-specific tools with no StatsPAI or Stata counterpart: `loo`,
  `loo_R2`, `kfold`, `loo_compare` (Chapters 11, 12, 14), posterior
  predictive checks; robit regression (Student-t link, Chapter 15);
  `stan_gamm4` splines (Chapter 22); the `brms` joint IV model of the Chile example; the
  regularized horseshoe regressions of the student-grades example.
- `arm::matching` propensity-score matching of the child-care (IHDP) example
  (Chapter 20): no program reproduces the package's matched set.
- Simulation-based examples (fake data drawn with R's random numbers:
  Sections 6.2, 6.5, 7.2, 8.2, Chapter 16) and plots.
- Examples whose data are only in the `rosdata` package's `.rda` files and
  have no code (bypass surgery), and exercises without code (risky
  behaviour, pollution, incentives, Lalonde, rodents).

No example was skipped for lack of data: everything is public in the
authors' repository.

## Data

`ros_data.py` downloads the 18 data files it needs from the authors'
repository at commit `d35682d` (2025-05-18) into `~/.cache/ros-data`
(override with `ROS_CACHE`):

| Name | File in avehtari/ROS-Examples | Chapters |
|---|---|---|
| `hibbs` | `ElectionsEconomy/data/hibbs.dat` | 7, 8, 9 |
| `earnings` | `Earnings/data/earnings.csv` | 6, 10, 12, 15 |
| `heights` | `PearsonLee/data/Heights.txt` | 6 |
| `kidiq` | `KidIQ/data/kidiq.csv` | 10, 11, 12 |
| `congress` | `Congress/data/congress.csv` | 10 |
| `beauty` | `Beauty/data/beauty.csv` | 10 |
| `introclass` | `Introclass/data/gradesW4315.dat` | 11 |
| `newcomb` | `Newcomb/data/newcomb.txt` | 11 |
| `unemp` | `Unemployment/data/unemp.txt` | 11 |
| `mesquite` | `Mesquite/data/mesquite.dat` | 12 |
| `nes` | `NES/data/nes.txt` | 13 |
| `wells` | `Arsenic/data/wells.csv` | 13, 14 |
| `roaches` | `Roaches/data/roaches.csv` | 15 |
| `storable2` | `Storable/data/2playergames.csv` | 15 |
| `golf` | `Golf/data/golf.txt` | 22 |
| `electric` | `ElectricCompany/data/electric.csv` | 19, 20 |
| `sesame` | `Sesame/data/sesame.csv` | 21 |
| `chile` | `ChileSchools/data/chile.csv` | 21 |

The authors' R code and notebooks are in [`original/`](original/) (see
[its README](original/README.md) for the source and licence).
