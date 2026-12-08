# Porting plan: Ramírez-Hassan, *Introduction to Bayesian Econometrics: A GUIded Toolkit using R*

Status: done (2026-12-08, StatsPAI 1.47.0): 13 chapter scripts, 74 compared, 59 ✅, 1 ⚠️,
1 ❌, 13 🎲 (see README and parity/PARITY.md). Deviations from this plan: ex1_2_eb is not
compared (the empirical-Bayes marginal likelihood has no maximum, and the planned `sp.nbreg`
fit is the wrong model); §3.2 uses the Dirichlet fitted to the bookmakers' odds; ex6_1_conj
dropped (§6.1 is the independent prior); ex6_9 and ex8_1_mle not compared (no Stata
counterpart); ex4_1 compared as the exact change-point posterior; ex6_3, ex7_2, ex9_1 and
ex13_4 use Mata Gibbs samplers on the Stata side (Stata's adaptive MH does not mix); ex6_6
stays ❌ (Stata's sampler and cut-point prior); ex9_2 Bayesian not run in Stata; ex10_2_mc3
and ex10_3 shown only; §11.2 uses its own B-spline basis; ch12 and ch14 are shown only.

An online textbook (CC BY-NC-SA 4.0) covering:
- conjugate models;
- MCMC;
- univariate, multivariate, time-series and panel models;
- BMA;
- nonparametric, machine-learning, causal and approximate methods.

The port covers the real-data applications and the simulated examples that have a StatsPAI
and Stata counterpart.

## Scope

- **Book's code:** `original/chapters/*.R`, 51 files (6818 lines), one per web page of the
  book. `original/BSTApp/` holds the GUI app, which is out of scope.
  - **File names are not section numbers**. Use the heading on line 1 of each file. For
    example, `sec14.R` is §1.3, `sec42.R` is §3.2.1, `sec43.R` is §3.3, `sec61.R` is §6.1,
    and `negative-binomial-model.R` is §6.7.
  - The example ids below use the book's chapter and section numbers.
  - Chapter 5 is the GUI chapter and has no code.
- **Data module:** `bst_data.py`, pinned to commit `349106c`. It has 27 real data sets
  (`DataApp`) and 31 simulation templates (`DataSim`). Main data sets used here:

  | Data set | Size |
  |---|---|
  | `1ValueFootballPlayers` | 335×13 |
  | `2HealthMed` | 12,975×22 |
  | `Utilities` | 2103×15 |
  | `4Institutions` | 64×7 |
  | `7HealthMed` | 25,950×9 |
  | `8PublicCap` | 816×8 |
  | `9VisitDoc` | 32,837×20 |
  | `16INTDEF` | 49×4 |
  | `18USAfiscal` | 306×5 |
  | `401k` | 9915×45 |
  | `MiningDataCarlin` | 112×2 |
  | `MarijuanaColombia` | 1156×11 |
  | `ExchangeRate` | 524×4 |
  | `DataOddsLIVvsMAN` | 24×4 |

- **Data sources in the R code.** The R code reads the CSVs from the moving `master` branch
  of the `besmarter/BSTApp` repository (`401k` from `BEsmarter-consultancy/BSTApp`).
  The port uses `read(name)` at the pinned commit; note this in each script's header cell.
- **Planned scripts:** 13 chapter scripts, 83 examples.
  - ✅ 42 are deterministic: closed-form conjugate posteriors, OLS and MLE anchors,
    enumeration BMA, Bayesian bootstrap with shared weights.
  - 🎲 18 are MCMC results, compared StatsPAI vs Stata within Monte Carlo error.
  - ⛔ 23 cannot be compared.
- **Parity of MCMC results.** R's `set.seed` draws cannot be reproduced, and MCMCpack, bayesm,
  brms and Stan results are not parity targets.
  - Each 🎲 compares `sp.bayes_*` with Stata `bayes:`/`bayesmh` on the same data and priors,
    within about 4 × MCSE.
  - `tools/compare.py` has no MCSE tolerance yet. Record 🎲 examples as ⚠️ in `PARITY_NOTES`
    with both MCSEs until it is extended.
- **Simulated examples.** The chapter scripts simulate with `set.seed`.
  - Draw the data in NumPy with a fixed seed and write a CSV for Stata.
  - Or use the matching `DataSim` template (e.g. `12SimLogitmodel`, `17SimNegBinmodel`,
    `18SimTobitmodel`, `22SimSUR`, `23SimIV`). The templates are fixed files, but they are
    not the book's draws.
- **Out of scope:**
  - §3.2.1 tangency portfolio: it downloads live Yahoo prices with `quantmod::getSymbols`,
    so the data are not fixed.
  - The BSTApp GUI.
  - Plotting-only code (`ggplot2`, `rgl`).

## Chapter plan

### ch01_basics.py — Ch 1, Basic formal concepts

- Original code: `sec11.R` (70 lines, §1.1), `sec12.R` (237, §1.2), `sec14.R` (65, §1.3).
- Data: inline vectors. §1.2 uses y = (0, 3, 2, 1, 0).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_1 | Bayes' rule posterior probabilities | sec11.R:1-70 | plain Python scalars | `display` | ✅ |
| ex1_2 | Poisson–Gamma posterior under a vague prior (shape, scale, mean) | sec12.R:1-60 | scalars (closed form) | `display`, `invgammap()` | ✅ |
| ex1_2_eb | empirical-Bayes (a0, b0) by maximising the marginal likelihood, which is negative binomial | sec12.R:60-120 (`optim`) | `sp.nbreg("y ~ 1", data=d)`: a0 = 1/α, b0 = μ·α | `nbreg y` | ✅ (5 observations; check convergence) |
| ex1_3 | decision theory: posterior mean (quadratic loss), median (absolute loss), k0/(k0+k1) quantile | sec14.R:1-65 | `scipy.stats.gamma.ppf` (exact; the book uses 1e6 draws) | `invgammap()` | ✅ (exact quantile; note that the book's value is from draws) |

### ch02_concepts.py — Ch 2, Conceptual differences between Bayesian and Frequentist approaches

- Original code: `sec24.R` (30 lines, §2.4), `sec26.R` (24, §2.6).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_4 | one-sided binomial p-value, ≥9 successes in 12 trials | sec24.R:1-30 | `scipy.stats.binom.sf(8, 12, 0.5)` | `bitesti 12 9 0.5` | ✅ |
| ex2_6 | 95% t interval and P(μ > 103) for n=50, mean 102, variance 10 | sec26.R:1-24 | scalars with `scipy.stats.t` | `display ttail()`, `invttail()` | ✅ |

### ch03_conjugate.py — Ch 3, Cornerstone models: conjugate families

- Original code: `sec42.R` (226 lines, §3.2.1), `sec43.R` (116 lines, §3.3).
- Data:
  - §3.2.1: inline counts y = (2, 2, 1), plus `read("DataOddsLIVvsMAN")` (24 bookmakers).
  - §3.3: `read("Utilities")`.
    - Keep only Electricity ≠ 0; y = log(Electricity).
    - X = LnPriceElect, IndSocio1, IndSocio2, Altitude, Nrooms, HouseholdMem, Children,
      Lnincome, 1 (sec43.R:23-29).
    - The prior is normal–inverse-gamma conjugate: a0 = d0 = 0.001, B0 = 1000·I.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_2 | Dirichlet–multinomial posterior for (Liverpool, draw, City) | sec42.R:1-100 | scalars (closed form) | Mata | ✅ |
| ex3_2_eb | empirical-Bayes Dirichlet hyperparameters from the bookmaker odds (`optim`, BFGS) | sec42.R:56-92 | no StatsPAI function — `scipy.optimize` | Mata `optimize()` | ✅ (hand-coded) |
| ex3_2_pred | posterior predictive of y0 = (2, 0, 3) | sec42.R:100-130 | closed form | Mata | ✅ |
| ex3_3 | posterior mean and sd of β, posterior of σ² | sec43.R:20-70 | `sp.bayes_regress("ly ~ ...", data=d, model="conjugate", prior_mean=0, prior_var=1000, sigma2_prior=(0.001, 0.001))` | Mata closed form | ✅ |
| ex3_3_lml | log marginal likelihood (`log_py`) and Bayes factors for several c0 | sec43.R:70-100 | `res.log_marginal_likelihood` for each c0 | Mata | ✅ |
| ex3_3_pred | posterior predictive of expected kWh and its 95% HDI from S = 10,000 draws | sec43.R:100-116 | draws from the result; `sp.mcmc.hpd_interval` | Mata draws, or Stata reads the NumPy draws | 🎲 |
| ex3_2_port | tangency portfolio with Yahoo data | sec42.R:130-226 | — | — | ⛔ (live data) |

### ch04_simulation.py — Ch 4, Simulation methods

- Original code: `sec51.R` (331 lines, §4.1.1–4.1.3), `sec52.R` (72, §4.2), `sec53.R` (201, §4.3),
  `sec54.R` (182, §4.4.4).
- Data: `read("MiningDataCarlin")` (112 years of coal-mine disaster counts); the other files
  use simulated data.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1 | Poisson change point by Gibbs, MH and HMC | sec51.R:1-331 | no StatsPAI function | none | ⛔ |
| ex4_2 | importance sampling | sec52.R | no StatsPAI function | none | ⛔ |
| ex4_3 | particle filter | sec53.R | no StatsPAI function | none | ⛔ |
| ex4_4 | Geweke (2004) checks of the posterior simulator | sec54.R | no StatsPAI function | none | ⛔ |
| ex4_1_mean | anchor: disaster means before and after the book's break year | sec51.R (data step) | pandas | `tabstat Count, by(period)` | ✅ |

### ch06_univariate.py — Ch 6, Univariate models

- Original code:
  - `sec61.R` (66 lines), `sec62.R` (94), `sec63.R` (22), `sec65.R` (68),
    `negative-binomial-model.R` (88);
  - `sec66.R` (50), `sec68.R` (75), `sec69.R` (23), `sec610.R` (30).
- Data:
  - `read("1ValueFootballPlayers")`, 335 players. y = log(Value), or log(ValueCens) in §6.8
    and §6.9. X = 1, Perf, Age, Age2, NatTeam, Goals, Exp, Exp2.
  - `read("2HealthMed")`:
    - §6.3: y = Hosp; X = 1, SHI, Female, Age, Age2, Est2, Est3, Fair, Good, Excellent.
    - §6.6: y = MedVisPrevOr; X = SHI, …, Excellent, PriEd, HighEd, VocEd, UnivEd, with no
      constant.
  - Simulated data in §6.2, §6.5, §6.7 and §6.10.
- Priors:
  - §6.1: b0 = 0, B0 = 1000·I, a0 = d0 = 0.0005 (sec61.R:15-20), MCMCpack's
    σ² ~ IG(c0/2, d0/2). In Stata: `bayes, normalprior(31.62) igammaprior(0.00025 0.00025)`.
    Check MCMCpack's c0/d0 halving against the Stata parameters.
  - §6.3: bayesm, A = I (prior variance 1).
  - §6.6: B0 = 1000·I and bayesm's cut-point reparameterisation (dstar).
  - §6.8 and §6.9: B0 = 1000·I, a0 = d0 = 0.001.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_ols | OLS of log(Value) | sec61.R:1-15 | `sp.regress("lvalue ~ Perf + Age + Age2 + NatTeam + Goals + Exp + Exp2", data=d)` | `regress lvalue Perf Age Age2 NatTeam Goals Exp Exp2` | ✅ |
| ex6_1 | `MCMCregress`, 5000 draws after 5000 burn-in | sec61.R:15-66 | `sp.bayes_regress(..., model="normal", prior_var=1000, sigma2_prior=(...))` | `bayes, normalprior(...) igammaprior(...) : regress ...` | 🎲 |
| ex6_1_conj | closed-form posterior (sec61.R:30-66 also computes it by hand) | sec61.R:30-66 | `sp.bayes_regress(..., model="conjugate", ...)` | Mata | ✅ |
| ex6_2_mle | logit MLE (simulated N = 10,000) | sec62.R:1-30 | `sp.logit("y ~ x2 + x3", data=d)` | `logit y x2 x3` | ✅ |
| ex6_2 | `MCMClogit`, and a hand-written MH started from the MLE | sec62.R:30-94 | `sp.bayes_regress(..., model="logit")` | `bayes: logit y x2 x3` | 🎲 |
| ex6_3_mle | probit MLE, Hosp | sec63.R | `sp.probit("Hosp ~ SHI + Female + ...", data=d)` | `probit Hosp SHI Female Age Age2 Est2 Est3 Fair Good Excellent` | ✅ |
| ex6_3 | `rbprobitGibbs`, R = 10,000 | sec63.R:1-22 | `sp.bayes_regress(..., model="probit", prior_var=1)` | `bayes, normalprior(1) : probit ...` | 🎲 |
| ex6_5_mle | multinomial logit MLE with alternative-specific attributes (`optim`; simulated) | sec65.R:1-40 | `sp.clogit(..., group="id")` on long data | `cmclogit` (after `cmset`) | ✅ |
| ex6_5 | MNL by MH | sec65.R:40-68 | `sp.bayes_regress(..., model="mlogit")` covers case-specific covariates only (check) | `bayes: cmclogit` is not supported; `bayes: clogit` on long data | 🎲 if sp accepts alternative-specific data; otherwise ⛔ |
| ex6_6_mle | ordered probit MLE, MedVisPrevOr | sec66.R | `sp.oprobit("MedVisPrevOr ~ SHI + ...", data=d)` | `oprobit MedVisPrevOr SHI ...` | ✅ |
| ex6_6 | `rordprobitGibbs`, 60,001 iterations, keep 5 | sec66.R:1-50 | `sp.bayes_regress(..., model="oprobit")` | `bayes: oprobit ...` | 🎲 (β priors matched; cut-point priors differ, so state this) |
| ex6_7_mle | negative binomial MLE (simulated) | negative-binomial-model.R:1-40 | `sp.nbreg` | `nbreg` | ✅ |
| ex6_7 | negative binomial by MH | negative-binomial-model.R:40-88 | `sp.bayes_regress(..., model="negbin")` | `bayes: nbreg` | 🎲 |
| ex6_8_mle | tobit MLE, log(ValueCens) censored below at 13.82 | sec68.R | `sp.tobit(d, y="lvc", x=[...], ll=13.82)` | `tobit lvc ..., ll(13.82)` | ✅ |
| ex6_8 | `MCMCtobit`, 50,000 draws after 10,000 burn-in | sec68.R:1-75 | `sp.bayes_regress(..., model="tobit", lower=13.82)` | `bayes, ... : tobit lvc ..., ll(13.82)` | 🎲 |
| ex6_9_qr | quantile regression at q = 0.5 and q = 0.9 | sec69.R | `sp.qreg(d, formula=..., quantile=q)` | `qreg ..., quantile(q)` | ✅ |
| ex6_9 | `MCMCquantreg`, q = 0.5 and q = 0.9 | sec69.R:1-23 | `sp.bayes_regress(..., model="quantile", quantile=q)` | none (`bayes:` does not support qreg) | ⛔ (sp runs) |
| ex6_10 | Bayesian bootstrap of OLS (Rubin) | sec610.R:1-30 | `sp.bayes_bootstrap("y ~ x", data=d, seed=...)`; export the Dirichlet weights | Stata runs `regress y x [aw=w_b]` for each saved weight vector | ✅ (exact, given shared weights) |

### ch07_multivariate.py — Ch 7, Multivariate models

- Original code: `sec71.R` (44 lines), `sec72.R` (38), `sec73.R` (61), `sec74.R` (63).
- Data:
  - `read("4Institutions")`, 64 countries. Y = (logpcGDP95, PAER); X = 1, logMort, Africa,
    Asia, Other. Conjugate prior: c0 = 100, Psi0 = 5·I, a0 = 5.
  - `read("Utilities")`, keeping only households with Electricity, Water and Gas all ≠ 0. Three
    log equations with different regressors (sec72.R:3-8). Prior: c0 = 100, V = 5·I, a0 = 3.
  - `read("7HealthMed")`: bivariate probit in stacked form, p = 2 (sec74.R).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_ols | equation-by-equation OLS (anchor) | sec71.R | `sp.regress` × 2 | `mvreg logpcGDP95 PAER = logMort Africa Asia Other` | ✅ |
| ex7_1 | conjugate multivariate regression: B_n, V_n, Ψ_n, a_n, and 10,000 draws | sec71.R:1-44 | no StatsPAI function — hand-coded NumPy | Mata | ✅ (closed form; the draws are 🎲 and optional) |
| ex7_2_fgls | SUR FGLS (anchor) | sec72.R | `sp.sureg({"e": ("ly1", X1), "w": ("ly2", X2), "g": ("ly3", X3)}, data=d)` | `sureg (ly1 X1) (ly2 X2) (ly3 X3)` | ✅ |
| ex7_2 | `rsurGibbs`, S = 10,000 | sec72.R:1-38 | `sp.bayes_sur([...], data=d, prior_var=100, ...)` | `bayesmh (ly1 ...) (ly2 ...) (ly3 ...), likelihood(mvnormal({Sigma,m}))` with an `iwishart` prior | 🎲 |
| ex7_3_2sls | 2SLS on the simulated IV data | sec73.R | `sp.ivreg` | `ivregress 2sls` | ✅ |
| ex7_3 | `rivGibbs` | sec73.R:1-61 | `sp.bayes_ivreg(...)` | `bayesmh` two-equation `mvnormal` | 🎲 |
| ex7_4_mle | bivariate probit MLE (anchor) | sec74.R | `sp.biprobit(d, y1=..., y2=..., x1=[...])` | `biprobit (y1 = ...) (y2 = ...)` | ✅ |
| ex7_4 | `rmvpGibbs`, 20,000 iterations, keep 5 | sec74.R:1-63 | `sp.bayes_mvprobit([f1, f2], data=d)` | none (`bayes:` does not support mvprobit) | ⛔ (sp runs) |

### ch08_time_series.py — Ch 8, Time series models

- Original code: `sec81.R` (123 lines), `sec82.R` (252), `sec83.R` (118), `sec84.R` (58).
- Data:
  - `read("16INTDEF")`, 49 years: y = i3; Xt = Δinf, Δdef (sec81.R:100-123).
  - `read("18USAfiscal")`, 306 quarters: first differences of ttr, gs and gdp (sec84.R:5);
    VAR(1) with a constant.
  - Simulated data in §8.1 (T = 200), §8.2 and §8.3.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_ols | OLS of i3 on Δinf, Δdef | sec81.R:100-110 | `sp.regress` | `regress i3 D.inf D.def` | ✅ |
| ex8_1_mle | DLM with random-walk coefficients by ML (`dlmMLE`) | sec81.R:1-60 | `sp.dlm("i3 ~ dinf + ddef", data=d, method="mle")` | `sspace` with random-walk states (write the state equations out) | ✅ (check the variance parameterisation) |
| ex8_1 | DLM by Gibbs (`dlmGibbsDIG`) | sec81.R:60-100 | `sp.dlm(..., method="gibbs")` | none | ⛔ (sp runs) |
| ex8_2_mle | ARMA by ML (simulated and INTDEF) | sec82.R:1-80 | `sp.arima(y, order=(p, 0, q))` | `arima y, ar(1/p) ma(1/q)` | ✅ |
| ex8_2 | Bayesian ARMA (`bayesforecast`, Stan HMC) | sec82.R:80-252 | `sp.bayes_arima(y, order=(p, 0, q))` | none (`bayes:` does not support arima) | ⛔ (sp runs) |
| ex8_3 | stochastic volatility (`stochvol::svsample`, simulated) | sec83.R:1-118 | `sp.stochvol(y)` | none | ⛔ (sp runs) |
| ex8_4_ols | VAR(1) by OLS on the differenced fiscal data | sec84.R | `sp.var(d, lags=1)` | `var dttr dgs dgdp, lags(1)` | ✅ |
| ex8_4 | Bayesian VAR (`bvartools`): independent normal and Wishart priors; Minnesota (κ0 = 2, κ1 = 0.5, κ3 = 5); IRFs for H = 10 | sec84.R:1-58 | `sp.bvar(d, lags=1, ...)` covers only the fixed-Σ Minnesota prior | `bayes: var ...` with matched priors; `bayesirf` | 🎲 for the Minnesota case if the hyperparameters can be mapped; otherwise ⛔ |

### ch09_longitudinal.py — Ch 9, Longitudinal/panel data models

- Original code: `sec91.R` (167 lines), `sec92.R` (25), `sec93.R` (155).
- Data:
  - `read("8PublicCap")`, 48 states × 17 years. log gsp ~ log pcap + log pc + log emp + unemp,
    with a random intercept by `id`. Priors: r0 = 5, R0 = 1, a0 = d0 = 0.001.
  - `read("9VisitDoc")`, 32,837 rows. DocVis ~ Age + Male + Sport + LogInc + GoodHealth +
    BadHealth, with `random = ~Sozh` by `id`. b0 = 0, B0 = I, r0 = 5; FixOD = 1. The chain is
    10,000 draws after 1000 burn-in, thin 10.
  - §9.3: simulated Poisson panel.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_ml | random-intercept model by ML (anchor) | sec91.R:1-20 | `sp.mixed(d, y="lgsp", x_fixed=[...], group="id", method="ml")` | `mixed lgsp lpcap lpc lemp unemp \|\| id:, mle` | ✅ |
| ex9_1 | `MCMChregress` | sec91.R:1-40 | `sp.bayes_mixed("lgsp ~ lpcap + lpc + lemp + unemp", data=d, group="id")` | `bayes: mixed lgsp ... \|\| id:` with igamma priors | 🎲 |
| ex9_1_t | simulated panel with Student-t errors | sec91.R:40-167 | no StatsPAI function (no t errors in `bayes_mixed`) | none | ⛔ |
| ex9_2_glm | pooled logit (the start values) | sec92.R:14 | `sp.logit("DocVis ~ Age + Male + Sport + LogInc + GoodHealth + BadHealth", data=d)` | `logit DocVis Age Male Sport LogInc GoodHealth BadHealth` | ✅ |
| ex9_2 | `MCMChlogit`, random intercept and Sozh slope | sec92.R:1-25 | `sp.bayes_mixed(..., family="logit", group="id", random=["Sozh"])` | `bayes: melogit DocVis ... \|\| id: Sozh, covariance(unstructured)` | 🎲 (long run) |
| ex9_3_glm | pooled Poisson (simulated) | sec93.R | `sp.poisson` | `poisson` | ✅ |
| ex9_3 | hierarchical Poisson by MCMC | sec93.R:1-155 | `sp.bayes_mixed(..., family="poisson")` | `bayes: mepoisson` | 🎲 |

### ch10_bma.py — Ch 10, Bayesian model averaging

- Original code: `sec102.R` (336 lines), `sec103.R` (192), `sec10_4.R` (167).
- Data: simulated.
  - §10.2: K = 10 regressors (K1 = 6 relevant, K2 = 4 irrelevant).
  - §10.3: 27 regressors; logit, gamma and Poisson outcomes.
  - The matching templates are `511SimNormalBMA`, `52SimLogitBMA`, `53SimGammaBMA` and
    `54SimPoissonBMA`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_2_bic | `BMA::bicreg` with Occam's window, OR = 50 | sec102.R:1-35 | `sp.bma("y ~ ...", data=d, method="bic", occam_ratio=50)` | none (`bmaregress` uses a g-prior only) | ⛔ (sp runs; deterministic) |
| ex10_2_enum | full enumeration of the 2¹⁰ models: g-prior marginal likelihoods, PMPs and PIPs | sec102.R:68-110 | `sp.bma(..., method="gprior", g=..., search="enumerate")` | Mata enumeration, or `bmaregress ..., gprior(fixed #)` if it enumerates (see `help bmaregress`) | ✅ |
| ex10_2_mc3 | `BMA::MC3.REG`, 500 iterations, and a hand-written MC³ | sec102.R:10-20, 120-336 | `sp.bma(..., search="mc3", draws=..., seed=...)` | `bmaregress` (MC³) | 🎲 |
| ex10_3 | `bic.glm` for logit, gamma and Poisson outcomes | sec103.R:1-192 | `sp.bma(..., family="binomial"/"gamma"/"poisson", method="bic", occam_ratio=50)` (check which families it supports) | none | ⛔ (sp runs) |
| ex10_4 | Gelfand–Dey estimate of the marginal likelihood vs the analytic value | sec10_4.R:1-167 | analytic: `sp.bayes_regress(..., model="conjugate").log_marginal_likelihood`; no StatsPAI function for Gelfand–Dey | Mata analytic | ✅ (analytic part) |

### ch11_semiparametric.py — Ch 11, Semi-parametric and nonparametric models

- Original code: `sec11_1.R` (838 lines), `sec11_2.R` (187).
- Data: `read("MarijuanaColombia")`, 1156×11 (LogMarijuana on prices and covariates), plus
  simulated data.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_1_ml | 2-component Gaussian mixture of regressions by ML (anchor) | — | `sp.fmm("LogMarijuana ~ ...", data=d, k=2)` | `fmm 2: regress LogMarijuana ...` | ✅ |
| ex11_1 | finite Gaussian mixtures and Dirichlet-process mixtures (`brms`, hand-written Gibbs) | sec11_1.R:1-838 | `sp.bayes_mixture("LogMarijuana ~ ...", components=2)`; `components="dp"` (check the argument) | none | ⛔ (sp runs) |
| ex11_2_ols | B-spline regression by OLS on a fixed basis (build the basis in NumPy and export it) | sec11_2.R:1-187 | `sp.regress` on the basis columns | `regress y b1-bK` | ✅ |
| ex11_2 | the same with `MCMCregress` | sec11_2.R | `sp.bayes_regress(..., model="normal")` | `bayes: regress y b1-bK` | 🎲 |

### ch12_ml.py — Ch 12, Machine learning

- Original code: `sec12.R` (237 lines), `sec12_2.R` (93), `sec12_3.R` (77), `sec12_4.R` (103),
  `sec12_5.R` (151).
- Data: simulated.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_2 | Bayesian LASSO (`bayesreg`) and spike-and-slab (`BoomSpikeSlab`) | sec12_2.R | `sp.bayes_shrink(..., prior="lasso"/"ssvs")` | none (`bayesselect` is not installed) | ⛔ (sp runs) |
| ex12_3 | BART (`BART::wbart`) | sec12_3.R | `sp.mcmc.bart(...)` | none | ⛔ (sp runs) |
| ex12_4 | Gaussian process regression (`DiceKriging`) | sec12_4.R | `sp.mcmc.gp_regress(...)` | none | ⛔ (sp runs) |
| ex12_5 | subsampling MCMC (consensus MC, SGLD) for logit | sec12_5.R | no StatsPAI function | none | ⛔ |

### ch13_causal.py — Ch 13, Causal inference

- Original code: `sec13_2.R` … `sec13_10.R`.
- Data: `read("401k")`, 9915 rows.
  - §13.3: y = net_tfa; X = e401, age, inc, fsize, educ, marr, twoearn, db, pira, hown, 1.
  - §13.4: p401 instrumented by e401.
  - §13.9: y on p401 plus the same controls, τ = 0.5.
  - The other sections use simulated data.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_3_ols | OLS under conditional independence | sec13_3.R:1-20 | `sp.regress("net_tfa ~ e401 + age + inc + fsize + educ + marr + twoearn + db + pira + hown", data=d)` | `regress net_tfa e401 age inc fsize educ marr twoearn db pira hown` | ✅ |
| ex13_3 | `MCMCregress` with MCMCpack's default (improper flat) prior | sec13_3.R:15 | `sp.bayes_regress(..., model="normal")` with a very diffuse prior | `bayes, prior({net_tfa:}, flat) prior({sigma2}, jeffreys) : regress ...` | 🎲 |
| ex13_4_2sls | 2SLS, p401 instrumented by e401 | sec13_4.R:130-145 | `sp.ivreg("net_tfa ~ age + ... + (p401 ~ e401)", data=d)` | `ivregress 2sls net_tfa age ... (p401 = e401)` | ✅ |
| ex13_4 | Bayesian IV by Gibbs (hand-written) | sec13_4.R:140-215 | `sp.bayes_ivreg(...)` | `bayesmh` two-equation `mvnormal` | 🎲 |
| ex13_7_mle | Heckman selection (simulated), anchor | sec13_7.R | `sp.heckman(d, y=..., x=[...], select=..., z=[...], method="mle")` | `heckman y x*, select(s = z*)` | ✅ |
| ex13_7 | Bayesian sample selection | sec13_7.R:1-154 | no StatsPAI function | `bayes: heckman` | ⛔ (no sp side) |
| ex13_9_qr | quantile regression at τ = 0.5 (`rq`) | sec13_9.R:1-20 | `sp.qreg(d, formula="net_tfa ~ p401 + ...", quantile=0.5)` | `qreg net_tfa p401 ..., quantile(.5)` | ✅ |
| ex13_9 | `MCMCquantreg`; general-Bayes IV quantile (GMM loss) | sec13_9.R:20-84 | `sp.bayes_regress(..., model="quantile", quantile=0.5)`; no StatsPAI function for the IV loss | none | ⛔ |
| ex13_2_other | RCT, SDiD, fuzzy RD, BETEL, doubly robust Bayes (simulated) | sec13_2, sec13_5, sec13_6, sec13_8, sec13_10 | no StatsPAI function for the Bayesian versions (`sp.sdid` is classical) | none | ⛔ (one cell; document) |

### ch14_approximate.py — Ch 14, Approximate Bayesian methods

- Original code: `sec14_1.R` (255 lines; ABC and BSL on `ExchangeRate`), `sec14_2.R` (246; INLA
  spatial on `antioquia`; variational Bayes).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_1 | ABC (`EasyABC`) and BSL on USD/EUR returns | sec14_1.R | `sp.mcmc.abc(...)` (rejection and BSL) | none | ⛔ (sp runs) |
| ex14_2 | INLA spatial model; variational Bayes | sec14_2.R | no StatsPAI function | none | ⛔ |

## Book-specific pitfalls

- **Moving source.** The online book changes, and the R files read CSVs from `master`. The
  module is pinned to `349106c` (21 April 2026). State the commit in each script. If the
  author changes a data set, move `COMMIT` in `bst_data.py` only on purpose.
- **Section numbers.** Take them from line 1 of each R file, not from its name (see Scope).
  `sec42.R` says "Theorem 4.2.1" in a comment but sits in §3.2.1.
- **MCMCpack priors.**
  - `B0` is a prior *precision*; the R code passes `solve(B0)`.
  - `c0` and `d0` are the IG shape and scale *before* halving: σ² ~ IG(c0/2, d0/2).
  - `sp.bayes_regress(sigma2_prior=(α₀, δ₀))` also means IG(α₀/2, δ₀/2).
  - Stata `igammaprior(a b)` takes the halved values; `normalprior(#)` takes a *standard
    deviation*.
- **bayesm priors.** `A` is a precision and `betabar` the prior mean. The ordered-probit cut
  points use a reparameterisation (`dstarbar`, `Ad`) that Stata `bayes: oprobit` does not
  have.
- **Filters.** Utilities is filtered on Electricity ≠ 0 in §3.3, and on all three utilities
  ≠ 0 in §7.2. Report N for each.
- **Variable construction.**
  - `Age2`, `Exp2` and `Perf2` already exist in the football data.
  - `ValueCens` is censored at exp(13.82).
  - log(gsp) etc. are built in the formulas.
- **Simulated data.** See Scope: NumPy with a fixed seed, or the `DataSim` templates. Never
  claim to match the book's simulated numbers.
- **Long runs.** `bayes: melogit` on 32,837 rows with a random slope (ex9_2) and 60,000
  ordered-probit iterations (ex6_6) are long. Pass `timeout_ms` and test a short chain
  first.
- **Packages not on CRAN or not runnable here** (`INLA`, `betel2`, Stan via
  `bayesforecast`). They are documented only.

## StatsPAI gaps found while planning

- Conjugate multivariate (matrix-normal / inverse-Wishart) regression in closed form: no
  StatsPAI function (`bayes_sur` is Gibbs).
- Dirichlet–multinomial model with empirical-Bayes hyperparameters: no StatsPAI function.
- Bayesian change-point (Poisson) model; particle filter; importance sampling: no StatsPAI
  function.
- Bayesian MNL with alternative-specific attributes: check `bayes_regress(model="mlogit")`;
  probably a gap.
- Bayesian panel models with Student-t errors: `bayes_mixed` has no t family.
- Bayesian sample selection (Heckman): no StatsPAI function.
- Bayesian / general-Bayes IV quantile regression; BETEL; Bayesian SDiD; Bayesian fuzzy
  RD; doubly robust Bayes: no StatsPAI function.
- INLA and variational Bayes: no StatsPAI function.
- Subsampling MCMC (consensus Monte Carlo, SGLD): no StatsPAI function.
- `sp.bvar`: no independent Normal–Wishart prior and no prior-mean option (see ex8_4).
- Tooling (repo, not StatsPAI): `tools/compare.py` has no MCSE-based tolerance for
  posterior means and standard deviations.

## Suggested order

1. ch01_basics.py, ch02_concepts.py, ch03_conjugate.py (S): closed forms; fixes the prior
   mapping.
2. ch06_univariate.py (M): 9 MLE/OLS anchors ✅, then the `bayes:` 🎲 runs.
3. ch07_multivariate.py (M): conjugate multivariate regression in Mata; SUR and IV with
   bayesmh.
4. ch10_bma.py (M): enumeration ✅ first, then MC³ 🎲.
5. ch09_longitudinal.py (M–L): `mixed` anchors, then the Bayesian mixed models (long runs).
6. ch08_time_series.py, ch13_causal.py, ch11_semiparametric.py (M): anchors first.
7. ch04_simulation.py, ch12_ml.py, ch14_approximate.py (S): mostly document-only cells.
