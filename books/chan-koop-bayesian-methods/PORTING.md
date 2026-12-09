# Porting plan: Chan, Koop, Poirier & Tobias, *Bayesian Econometric Methods* (2nd ed.)

Status: done (2026-12-08, StatsPAI 1.47.0; 2026-12-09, StatsPAI 1.48.0 adds 20.1 and 20.2): 10 chapter
scripts (Chapters 11–20), 39 compared, 29 ✅, 0 ⚠️, 0 ❌, 10 🎲; see the README and `parity/PARITY.md`. Bayesian models without a StatsPAI
sampler are compared through their ML/OLS anchors and listed as not covered.

A book of exercises with worked solutions (CUP, 2nd ed. 2019). Chapters 11–20
come with Matlab programs. The port covers the real-data exercises and the simulated exercises
that have a Stata counterpart. Pure sampler-teaching exercises are documented only.

## Scope

- **Book's code.** Matlab in `original/ch11/` … `original/ch20/`, 112 files. The Chapter 17–20
  folders use the site's `code_for_exercise_k/` layout. Chapters 1–10 are analytical and have no
  code.
- **File names.**
  - Many file names keep the **1st-edition** numbering. For example, `ch13q2_000.m` is
    Exercise 12.13 in the 2nd edition, and `ch11q13.m` is Exercise 12.3.
  - The example ids below use the **2nd-edition** exercise numbers, taken from the chapter
    pages. The scratchpad copies of those pages, `ck/c11.html` … `c20.html`, are not durable,
    so check the numbers against the site's chapter pages.
- **Data module:** `bem_data.py`, 26 data sets (see the README table).
  - Column names exist for `hprice`, `yankees`, `rats`, `acsdata`, `realgdp`, `us_macrodata`
    and `nyse`.
  - `affdata2`, `tobit_data` and `raw_cigdata` come as `v1…vN`. The programs index them by
    column number, so the line references below give the column map.
- **Planned scripts:** 10 chapter scripts, 73 examples.
  - ✅ 24 are deterministic: OLS and MLE anchors, closed-form conjugate posteriors.
  - 🎲 11 are MCMC or Monte Carlo results, compared within Monte Carlo error.
  - ⛔ 38 cannot be compared: mostly samplers with no StatsPAI or Stata counterpart. They
    are documented, not ported.
- **Parity of MCMC results.** The Matlab programs seed from `clock`, so they cannot be
  reproduced, and the book's numbers are not a parity target.
  - Each 🎲 compares StatsPAI with Stata within Monte Carlo error (about 4 × MCSE).
  - Simulated data are drawn in NumPy with a fixed seed and written to CSV for Stata.
  - `tools/compare.py` has no MCSE tolerance yet. Use `PARITY_MC` only for probability-type
    scalars (ex17_1_prob). Record the others as ⚠️ in `PARITY_NOTES` with both MCSEs until
    compare.py is extended.
- **Out of scope:** the helper functions (`tdis_rnd.m`, `chis_rnd.m`, `invgaussrnd.m`,
  `truncnorm2.m`, `gamm_rnd.m`, `wish.m`, `Draw_*.m`, `SURform*.m`, `mlag2.m`, …). They are
  random-number or reshaping utilities.

## Chapter plan

### ch11_posterior_simulation.py — Ch 11, Basics of Random Variate Generation and Posterior Simulation

- Original code: `original/ch11/` — `gendat.m` (86 lines), `ch11q3a.m` (22), `ch11q3.m` (51),
  `ch11q3e.m` (88), `acceptreject.m` (73), `accept_sampling.m` (90),
  `importance_sampling2.m` (32), `ch11q4.m` (45), `ch11q5.m` (127).
- Data: simulated.
  - `ch11q3a.m` writes `ch2q2.out`, which is not published. Regenerate it in NumPy with the
    n, β and h set in `ch11q3a.m:1-22`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_2 | sample moments of RNG draws vs known values | gendat.m:1-86 | — | — | ⛔ (RNG demonstration) |
| ex11_3 | natural-conjugate posterior means and sds of β, h (analytic) on the ch2q2 data | ch11q3.m:1-51 | `sp.bayes_regress("y ~ x", model="conjugate", prior_mean=..., prior_var=..., sigma2_prior=(v0, v0*s02))` | Mata closed form | ✅ |
| ex11_3_mc | the same by direct Monte Carlo from the posterior | ch11q3e.m:1-88 | `sp.bayes_regress(..., model="conjugate", draws=R, seed=...)` draws | Mata draws, or Stata reads the NumPy draws | 🎲 |
| ex11_5 | analytic vs Monte Carlo posterior moments | ch11q5.m:1-127 | as ex11_3 | Mata | ✅ (analytic part) |
| ex11_7 | accept–reject sampler | acceptreject.m; accept_sampling.m | no StatsPAI function | none | ⛔ |
| ex11_12 | importance sampling | importance_sampling2.m; ch11q4.m | no StatsPAI function | none | ⛔ |

### ch12_mcmc.py — Ch 12, Posterior Simulation via Markov Chain Monte Carlo

- Original code: `original/ch12/` (21 files).
- Data:
  - `read("hprice")`, 546×12: y = price; X = 1, lot_siz, #bed, #bath, #stor
    (`ch13q2_000.m:1-6`).
  - `read("yankees")`, 97×8: y = PCT; X = 1, OBP, SLG, ERA (`ch13q4_000.m:9-10`;
    `linreg_ma1.m`).
  - `read("raw_cigdata")`, through `clean_prodfun.m` (11 lines). The cleaned file
    `prod_function` is not published, so rebuild it in the script.
  - `read("lightbulbdata")`, 1000×2 (v1 = lifetime, v2 = type).
  - `read("coaldata")`, 112×1.
- Prior for ex12_13 and ex12_14 (`ch13q2_000.m:7-22`): an independent Normal–Gamma prior.
  - b0 = (0, 10, 5000, 10000, 10000).
  - V0 = diag(10000², 25, 2500², 5000², 5000²).
  - s0⁻² = 4e-8 and v0 = 5, so σ² ~ IG(v0/2, v0·s0²/2).
  - In StatsPAI: `prior_mean=b0, prior_var=np.diag(V0), sigma2_prior=(5, 5/4e-8)`.
  - In Stata: `normal()` priors per coefficient plus `prior({sigma2}, igamma(2.5, 2.5/4e-8))`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_3 | Gibbs sampler for a bivariate normal (simulated) | ch11q13.m:1-62 | no StatsPAI function | none | ⛔ |
| ex12_4 | slice samplers | slice_sampling_3x2.m; slice_mixture3.m | no StatsPAI function | none | ⛔ |
| ex12_6 | lognormal lifetimes by bulb type, conjugate priors | fit_lightbulb.m:1-140 | `sp.bayes_regress("lny ~ 1", data=sub, model="conjugate", ...)` per type | `bayes: regress lny if type==k` with matched priors, or Mata closed form | ✅ (closed form per type) |
| ex12_7 | Poisson change point on coal disasters | count_changepoint.m:1-98 | no StatsPAI function | none | ⛔ |
| ex12_13_ols | OLS anchor on hprice | ch13q2_000.m:23-24 | `sp.regress("price ~ lot_siz + bed + bath + stor", data=d)` | `regress price lot_siz bed bath stor` | ✅ |
| ex12_13_hom | independent Normal–Gamma Gibbs, homoskedastic | ch13q2_000.m:7-22 (prior) | `sp.bayes_regress(..., model="normal", prior_mean=b0, prior_var=V0, sigma2_prior=(5, 5/4e-8))` | `bayes, prior(...) : regress ...` | 🎲 |
| ex12_13 | heteroskedasticity of known form, MH-within-Gibbs | ch13q2_000.m:25-170; ch13q2w.m | no StatsPAI function | `bayesmh price ..., likelihood(llf(...))` | ⛔ (no sp side) |
| ex12_14 | Student-t errors with unknown ν | ch13q3_000.m:1-169 | `sp.bayes_regress(..., model="t")` (check the ν prior in its docstring) | `bayesmh price ..., likelihood(t({sigma2}, {df}))` with the book's priors | 🎲 if the ν priors can be matched; otherwise ⚠️ |
| ex12_15_mle | anchor: regression with AR(1) errors on yankees | — | `sp.arima(y, order=(1,0,0), exog=X)` | `arima PCT OBP SLG ERA, ar(1)` | ✅ |
| ex12_15 | AR(p) errors, noninformative prior; Savage–Dickey for ρ = 0 | ch13q4_000.m:1-185 | no StatsPAI function (`bayes_arima` has no regressors); `sp.savage_dickey` needs a result | none | ⛔ |
| ex12_16_mle | anchor: regression with MA(1) errors on yankees | — | `sp.arima(y, order=(0,0,1), exog=X)` | `arima PCT OBP SLG ERA, ma(1)` | ✅ |
| ex12_16 | MA(1) errors, MH | linreg_ma1.m:1-80; llike_MA1.m | no StatsPAI function | none | ⛔ |
| ex12_17_ols | Cobb–Douglas OLS anchor on the cleaned production data | clean_prodfun.m; manufact_gibbs.m:1-55 | `sp.regress` | `regress` | ✅ |
| ex12_17 | Gibbs with inequality constraints (and the diminishing-returns variant) | manufact_gibbs.m; manufact_diminish_000.m | no StatsPAI function | none | ⛔ |
| ex12_18 | SUR Gibbs (simulated) | gibbs_sur_000.m:1-107 | `sp.bayes_sur([f1, f2], data=d)` | `bayesmh (y1 ...) (y2 ...), likelihood(mvnormal({Sigma,m}))` | 🎲 |
| ex12_19 | convergence diagnostics; numerical standard errors | diagnostics.m; gibbs_convergence.m; sim_check.m; num_variance.m | `sp.mcmc.geweke_diag`, `sp.mcmc.gelman_rubin`, `sp.mcmc.mcmc_ess` on draws passed to both sides | no Geweke command; `bayesstats ess` for ESS | ⛔ (document; optional ESS check on shared draws) |

### ch13_hierarchical.py — Ch 13, Hierarchical Models

- Original code: `original/ch13/rats_gibbs.m` (130), `centered_parm*.m`,
  `uncentered_parm*.m`, `gen_nonpdata.m`, `nonparm_ex.m`.
- Data: `read("rats")`, 30 rats with weights w1–w5 at days 8, 15, 22, 29 and 36. Reshape
  to long format (150 rows).
- Priors (`rats_gibbs.m`): σ² ~ IG(a = 3, b = 1/40); θ₀ ~ N(η = (100, 15), ·).
  Σθ⁻¹ ~ Wishart(ρ = 5, (ρR)⁻¹) with R = diag(100, 0.25). The chain is 10,000 iterations with
  500 burn-in.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_4_reml | anchor: random intercept and slope, ML | — | `sp.mixed(d, y="w", x_fixed=["day"], group="rat", x_random=["day"], method="ml")` | `mixed w day \|\| rat: day, covariance(unstructured) mle` | ✅ |
| ex13_4 | hierarchical linear growth model, Gibbs | rats_gibbs.m:1-130 | `sp.bayes_mixed("w ~ day", data=d, group="rat", random=["day"], ...)` | `bayes, iwishartprior(5 ...) : mixed w day \|\| rat: day, covariance(unstructured)` | 🎲 (match the priors; see pitfalls) |
| ex13_6 | centred vs non-centred parameterisation (simulated) | centered_parm*.m; uncentered_parm*.m | no StatsPAI function | none | ⛔ |
| ex13_7 | nonparametric regression with a smoothness prior (simulated) | gen_nonpdata.m; nonparm_ex.m | no StatsPAI function | none | ⛔ |

### ch14_latent_variable.py — Ch 14, Latent Variable Models

- Original code: `original/ch14/` (15 files).
- Data:
  - `read("affdata2")` (`clean_affdata.m`):
    - constant = v3, male = v4, ys_married = v6, kids = v7, relig = v8, ed = v9,
      happ_mar = v12, num_aff = v13;
    - affair = num_aff > 0, religious = relig > 3, happy = happ_mar ≥ 4;
    - check the exact cut-offs in the file.
  - `read("tobit_data")`: y = weeks (censored at 0 and 52); X = 1 plus v4–v7
    (`tobit_gibbs_000.m`). Check which column is `weeks`.
  - `read("tradedata")`; `read("healthdata")` (with `readme_health.txt`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_2 | probit Gibbs (Albert–Chib) on simulated data | gen_probitdat.m:1-74 | `sp.bayes_regress(..., model="probit")` | `bayes: probit` | 🎲 |
| ex14_3_mle | probit MLE for affairs | clean_affdata.m:1-98 | `sp.probit("affair ~ male + ys_married + kids + religious + ed + happy", data=d)` | `probit affair male ys_married kids religious ed happy` | ✅ |
| ex14_3 | probit posterior, 2000 iterations / 500 burn-in | clean_affdata.m | `sp.bayes_regress(..., model="probit", prior_var=...)` | `bayes, prior(...) : probit ...` | 🎲 |
| ex14_5 | ordered probit Gibbs (simulated `ordprob_dat`) | ord_prob.m; ord_prob2.m | `sp.bayes_regress(..., model="oprobit")`; MLE anchor `sp.oprobit` | `bayes: oprobit`; `oprobit` | 🎲 (and ✅ for the MLE) |
| ex14_7 | multinomial probit (simulated) | mnprobit3.m:1-136 | `sp.bayes_mnprobit(...)` | none (`bayes:` does not support cmmprobit) | ⛔ |
| ex14_9_mle | two-limit tobit MLE | tobit_gibbs_000.m | `sp.tobit(d, y="weeks", x=[...], ll=0, ul=52)` | `tobit weeks x*, ll(0) ul(52)` | ✅ |
| ex14_9 | two-limit tobit Gibbs, 5500 iterations / 500 burn-in | tobit_gibbs_000.m:1-67 | `sp.bayes_regress(..., model="tobit", lower=0, upper=52)` | `bayes: tobit weeks x*, ll(0) ul(52)` | 🎲 |
| ex14_13 | ordered treatment model (health data) | clean_healthdata.m; ord_treat_gen.m | no StatsPAI function | none | ⛔ |
| ex14_14_mle | stochastic frontier MLE on the simulated DGP | ch14q13dgp.m:1-26 | `sp.frontier(d, y="y", x=[...], dist="exponential")` (check the DGP's inefficiency distribution) | `frontier y x*, distribution(exponential)` | ✅ |
| ex14_14 | Bayesian stochastic frontier | ch14q13.m:1-164 | no StatsPAI function | none | ⛔ |
| ex14_15 | two-part model of trade volumes | twopart.m; twopart_trade.m:1-71 | `sp.probit("d ~ 1")` plus `sp.regress("lny ~ 1", data=pos)` as MLE anchors | `probit d`; `regress lny if trade>0` | ✅ (anchors only; the Bayesian part is ⛔) |
| ex14_19 | missing-data Gibbs (simulated) | missdata.m:1-150 | no StatsPAI function | none | ⛔ |

### ch15_mixtures.py — Ch 15, Mixture Models

- Original code: `original/ch15/` (9 files).
- Data: `read("responses")`, 17×30; `read("wages")`, 1000×1; `read("acsdata")`, 888×2 (y, ed).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex15_5 | normal-mixture approximations of lognormal, χ²₃ and bimodal targets (simulated) | lognorm_mix_000.m; chi3_mix.m; bimod_mix.m | `sp.bayes_mixture("y ~ 1", data=d, components=k)` | none (`bayes: fmm` is not supported) | ⛔ (sp runs; no Stata reference) |
| ex15_7_mle | two-component mixture on the schizophrenia response means: ML anchor | schiz.m:1-123 | `sp.fmm("y ~ 1", data=d, k=2)` | `fmm 2: regress y` | ✅ |
| ex15_7 | the same by Gibbs | schiz.m | `sp.bayes_mixture("y ~ 1", components=2)` | none | ⛔ |
| ex15_9 | skew-normal regression on wages | skew_normal.m:1-104; plot_skew.m | no StatsPAI function | none | ⛔ |
| ex15_11_qreg | anchor: median-type quantile regression at p = 0.25 | quantilereg_withscale.m:23 | `sp.qreg(d, formula="y ~ ed", quantile=0.25)` | `qreg y ed, quantile(.25)` | ✅ |
| ex15_11 | Bayesian quantile regression (asymmetric Laplace with scale), p = 0.25 | quantilereg_withscale.m:1-88 | `sp.bayes_regress("y ~ ed", model="quantile", ...)` (check how to set the quantile) | none (`bayes:` does not support qreg) | ⛔ |

### ch16_model_comparison.py — Ch 16, Model Comparison, Selection and Big Data

- Original code: `original/ch16/` — `mlcalc.m` (119), `ch16q3.m` (212), `ssvs.m` (95),
  `LASSO.m` (153), `smithkohn.m` (132).
- Data: `read("growth")`, 72 countries; y = GDP growth plus 41 regressors.
  - `ch16q3.m:23` demeans the regressors.
  - g0 = 1/K² if K² > n, else 1/n (BRIC; lines 58-63).
  - MC³ with 100 burn-in draws (lines 86-91).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex16_3 | marginal likelihood: analytic vs Gelfand–Dey/Chib on simulated data | mlcalc.m:1-119 | `sp.bayes_regress(..., model="conjugate").log_marginal_likelihood` | Mata closed form | ✅ (analytic part; the numerical estimators are ⛔) |
| ex16_6_ols | OLS on all 41 regressors (anchor) | — | `sp.regress` | `regress` | ✅ |
| ex16_6 | BMA with a g-prior (BRIC) via MC³: inclusion probabilities, posterior means | ch16q3.m:1-212 | `sp.bma("gdp_growth ~ ...", data=d, method="gprior", g="benchmark", search="mc3", draws=..., seed=...)` | `bmaregress gdp_growth x*, gprior(bric) mprior(uniform)` (Stata 18) | 🎲 |
| ex16_7 | SSVS (simulated) | ssvs.m:1-95 | `sp.bayes_shrink(..., prior="ssvs")` | none (`bayesselect` is not installed) | ⛔ |
| ex16_8 | Bayesian LASSO on growth | LASSO.m:1-153 | `sp.bayes_shrink("gdp_growth ~ ...", data=d, prior="lasso")` | none | ⛔ (sp runs; no Stata reference) |
| ex16_9 | Smith–Kohn nonparametric selection (simulated) | smithkohn.m:1-132 | no StatsPAI function | none | ⛔ |

### ch17_univariate_ts.py — Ch 17, Univariate Time Series Methods

- Original code: `original/ch17/code_for_exercise_1/ar_geweke88.m` (87),
  `code_for_exercise_2/TAR_homo.m` (113) and `TAR_thresh.m` (153),
  `code_for_exercise_3/TAR_other_triggers.m` (180), `code_for_exercise_4/TAR_hetero.m` (240),
  `code_for_exercise_5/sims_uhlig.m` (78).
- Data: `read("realgdp")`, 234 quarters.
  - ar_geweke88 uses AR(3) in log levels with a constant (rows p+1…T) and a noninformative
    prior. The posterior of β is multivariate t around OLS, with 200,000 draws.
  - The TAR programs use growth rates (`dyraw`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex17_1 | posterior mean = OLS of the AR(3) in logs | ar_geweke88.m:1-17 | `sp.regress("ly ~ ly1 + ly2 + ly3", data=d)` | `regress ly L(1/3).ly` | ✅ |
| ex17_1_prob | posterior probabilities of explosive / complex roots from 200,000 t draws | ar_geweke88.m:18-87 | NumPy t draws from the `sp.regress` output (no StatsPAI function for the root probability) | Mata draws, or Stata reads the NumPy draws | 🎲 `PARITY_MC = {"ex17_1_prob": 200000}` |
| ex17_2 | TAR with a natural-conjugate prior: posterior over threshold and delay on a grid (closed form per grid point) | TAR_homo.m:1-113; TAR_thresh.m | no StatsPAI function (hand-coded NumPy on `sp.regress` blocks) | Mata | ✅ |
| ex17_2_ls | anchor: least-squares threshold estimate | — | `sp.threshold("dy ~ dy1 + dy2 + dy3", data=d, threshold="dy1")` (check the delay) | `threshold dy, threshvar(L.dy) regionvars(L(1/3).dy)` | ✅ |
| ex17_3 | TAR with other triggers; heteroskedastic TAR | TAR_other_triggers.m; TAR_hetero.m | no StatsPAI function | none | ⛔ |

### ch18_state_space.py — Ch 18, State Space and Unobserved Components Models

- Original code: `original/ch18/code_for_exercise_1/UC.m` (67),
  `_2/UC_output_gap.m` (109), `_3/UC_noncen_sim.m` (109), `_4/DF.m` (128),
  `_5/Markov_switch.m` (198) and `linreg_MS.m` (127).
- Data: `read("uspce_2015q4")`, `read("usgdp_2015q4")`, `read("freddata_q")` (225×257),
  `read("usgdp")`.
  - Markov_switch uses y = 100·Δlog GDP.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex18_1_mle | anchor: local level model by ML | — | `sp.dlm("y ~ 1", data=d, method="mle")` (check that it is the local level) | `ucm y, model(llevel)` | ✅ |
| ex18_1 | UC model by Gibbs, priors IG(3, 2) and IG(3, 0.125) | UC.m:1-67 | `sp.dlm(..., method="gibbs")` | none (no Bayesian UC in Stata) | ⛔ (sp runs) |
| ex18_2 | output gap UC with an AR(2) cycle | UC_output_gap.m | no StatsPAI function | `sspace` could do the ML version | ⛔ |
| ex18_4 | dynamic factor model on 257 series, Gibbs | DF.m:1-128 | no StatsPAI function | none | ⛔ |
| ex18_5_mle | anchor: 2-state Markov-switching mean by ML | — | `sp.mswitch("y", data=d, states=2, model="dr")` | `mswitch dr y, states(2)` | ✅ |
| ex18_5 | Markov switching by Gibbs | Markov_switch.m:1-198; linreg_MS.m | no StatsPAI function | none | ⛔ |

### ch19_volatility.py — Ch 19, Time Series Models for Volatility

- Original code: `original/ch19/code_for_exercise_1/SV_AUD_eg.m` (60) and `SVRW.m`,
  `_2/UCSV_gam.m` (120), `_3/SVM.m` (88), `_4/ARCH.m` (131), `_5/GARCH.m` (131) and
  `loglike_garch.m`.
- Data: `read("audusd")`, `read("uscpi_2015q4")`, `read("dff")`, `read("sp500")`,
  `read("nyse")` (528 rows).
  - ARCH and GARCH use y = 100·return.
  - ARCH.m loads `ch17q7.out`, the MLE from a first run, which is not published. Rebuild it
    from ex19_4_mle.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex19_1 | stochastic volatility, AUD/USD | SV_AUD_eg.m; SVRW.m | `sp.stochvol("ret", data=d)` | none | ⛔ (sp runs) |
| ex19_2 | UC-SV for inflation; SV-in-mean | UCSV_gam.m; SVM.m | no StatsPAI function | none | ⛔ |
| ex19_4_mle | ARCH(4) MLE on the NYSE returns | ARCH.m:1-131 (start values) | `sp.garch(y, p=0, q=4)` | `arch y, arch(1/4)` | ✅ |
| ex19_4 | ARCH(4) posterior by MH (100,000 draws) | ARCH.m:1-131 | no StatsPAI function | none (`bayes:` does not support arch) | ⛔ |
| ex19_5_mle | GARCH(1,1) MLE | GARCH.m; loglike_garch.m | `sp.garch(y, p=1, q=1)` | `arch y, arch(1) garch(1)` | ✅ (presample: see pitfalls) |
| ex19_5 | GARCH(1,1) posterior | GARCH.m:1-131 | no StatsPAI function | none | ⛔ |

### ch20_multivariate_ts.py — Ch 20, Multivariate Time Series Methods

- Original code: `original/ch20/code_for_exercise_1/VAR.m` (85) and `construct_IR.m`,
  `_2/bvar_minnesota.m` (170), `_5/VAR_SVSS.m` (324), `_6/VAR_TVP.m` (125), `_7/VAR_SV.m` (108).
- Data: `read("us_macrodata")`, 219 quarters (INFLATION, UNRATE, FEDFUNDS);
  `read("us_macrodata1")`.
  - VAR.m: p = 2, independent Normal–Wishart prior. β₀ = 0; the prior precision is 1 on
    intercepts and 1/10 on slopes. ν₀ = n + 3, S₀ = I. 20,000 draws with 1000 burn-in.
  - bvar_minnesota.m: p = 1, with constant. Minnesota prior with **mean 0** on all
    coefficients; a_bar = (0.5, 0.25, 100); σ²ᵢ from AR(p) regressions; Σ fixed. This gives a
    closed-form posterior.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex20_1_ols | VAR(2) by OLS (anchor) | — | `sp.var(d, variables=[...], lags=2)` | `var INFLATION UNRATE FEDFUNDS, lags(1/2)` | ✅ |
| ex20_1_nw | VAR(2) with an independent Normal–Wishart prior, Gibbs (impulse responses not compared) | VAR.m:1-85 | `sp.bvar(..., prior="normal-wishart", prior_mean=0, coef_prior_var=[1]*6+[10], sigma_df=6, sigma_scale=1)` (StatsPAI 1.48.0) | `bayes, minniwishprior(mean(0,0,0) cov(C) df(6) scale(I)) : var ..., lags(1/2)` | 🎲 |
| ex20_2 | Minnesota BVAR(1) with fixed Σ, closed form | bvar_minnesota.m:1-170 | `sp.bvar(d, lags=1, prior_mean=0, lambda1=√.5, lambda2=√.5, lambda3=1, lambda4=10/√.5)` (StatsPAI 1.48.0; Σ fixed at the AR variances, the book uses the OLS covariance) | `bayes, minnfixedcovprior(mean(0,0,0) ...) : var ..., lags(1)` | 🎲 |
| ex20_5 | VAR with SSVS | VAR_SVSS.m:1-324 | no StatsPAI function | none | ⛔ |
| ex20_6 | TVP-VAR | VAR_TVP.m:1-125 | no StatsPAI function (`sp.tvp_var` is Kalman/forgetting, not MCMC) | none | ⛔ |
| ex20_7 | VAR with stochastic volatility | VAR_SV.m:1-108 | no StatsPAI function | none | ⛔ |

## Book-specific pitfalls

- **Numbering.** Use the 2nd-edition exercise numbers for the ids, even where the file name
  carries the 1st-edition number (`ch13q2_000.m` = 12.13, `ch13q3_000.m` = 12.14,
  `ch13q4_000.m` = 12.15, `ch11q13.m` = 12.3, `ch11q7.m` = 12.8, `ch14q13.m` = 14.14,
  `ch16q3.m` = 16.6).
- **Unpublished intermediate files.** Rebuild each one, and say how in the script:
  - `prod_function`, from `clean_prodfun.m`;
  - `nonparm_data`, from `gen_nonpdata.m` (simulated);
  - `ordprob_dat`, from `ord_prob.m` (simulated);
  - `health_clean`, from `clean_healthdata.m`;
  - `stoch_front.out`, from `ch14q13dgp.m` (simulated);
  - `postvar.out`, from a first run of `ch13q2_000.m`: the posterior variance used as the
    proposal scale;
  - `ch2q2.out`, from `ch11q3a.m`;
  - `ch17q7.out`, the ARCH MLE.
- **Gamma parameterisations.**
  - Koop's Gamma(s⁻², ν) has mean s⁻² and ν degrees of freedom.
  - Matlab `gamrnd(a, b)` uses shape and scale.
  - Stata `igamma(a, b)` uses shape and the scale of 1/x.
  - `sp.bayes_regress(sigma2_prior=(α₀, δ₀))` means σ² ~ IG(α₀/2, δ₀/2).
  - `LASSO.m` warns about this itself (lines 3-4). Write the mapping in a markdown cell.
- **Wishart for the rats.** The book puts Wishart(ρ, (ρR)⁻¹) on Σθ⁻¹. Stata
  `iwishartprior(5, ., S)` puts IW(ρ, S) on Σθ, so S = ρR. Check that the same holds for
  `sp.bayes_mixed(re_prior=...)`.
- **Presample.** `GARCH.m` starts σ² at `sig20`; Stata `arch` starts it at the mean of ε²;
  `sp.garch(presample="stata")` copies Stata. For parity, compare sp with Stata, not with
  the Matlab MLE.
- **Seeds.** Every Matlab program seeds from `clock`. The book's printed numbers are one run,
  so treat them as approximate.
- **`growth` layout.** `bem_data` reshapes the file from 6 lines per country to one row. Its
  column names contain spaces and parentheses (`std(BMP)`), so rename them to identifiers
  before building formulas or Stata variable names.
- **BMA g convention.** The book's g0 is a prior *precision* factor. Stata `gprior(bric)`
  sets g = max(n, K²) on the variance side. Check which side `sp.bma(g="benchmark")` uses.
- **Long runs.** `bmaregress` with 41 regressors and `bayes: mixed` / `bayes: tobit` are
  minutes, not hours. Still, pass `timeout_ms` for them.

## StatsPAI gaps found while planning

- Bayesian regression with heteroskedasticity of known form (variance a function of z with
  parameters α): no StatsPAI function.
- Bayesian regression with AR(p) or MA(1) errors and regressors: `bayes_arima` has no
  `exog`.
- Change-point models (Poisson count change point; regression change point): no StatsPAI
  function.
- Inequality-constrained linear regression posterior: no StatsPAI function.
- Bayesian stochastic frontier: no StatsPAI function.
- Ordered treatment model; skew-normal regression; Bayesian missing-data regression: no
  StatsPAI function.
- Threshold autoregression, Bayesian (conjugate TAR over the threshold and delay grid): no
  StatsPAI function. `sp.threshold` is the least-squares version.
- Unobserved-components output-gap model with an AR(2) cycle, and dynamic factor models: no
  StatsPAI function.
- Bayesian Markov switching: no StatsPAI function (`sp.mswitch` is MLE).
- Bayesian ARCH/GARCH (MH): no StatsPAI function.
- UC-SV and SV-in-mean: no StatsPAI function (`sp.stochvol` is the basic SV).
- SSVS-VAR, Bayesian TVP-VAR and VAR-SV: no StatsPAI function. (StatsPAI 1.48.0 added the
  independent Normal–Wishart BVAR and the Minnesota prior mean, now used for 20.1 and 20.2;
  the Koop–Korobilis hyperparameters map to λ₁ = λ₂ = √0.5, λ₃ = 1, λ₄ = 10/√0.5.)
- Tooling (repo, not StatsPAI): `tools/compare.py` has no MCSE-based tolerance for
  posterior means and standard deviations.

## Suggested order

1. ch17_univariate_ts.py (S): OLS, t-draw probabilities with `PARITY_MC`, closed-form TAR.
2. ch14_latent_variable.py (M): probit and tobit MLEs ✅, then `bayes: probit/oprobit/tobit` 🎲.
3. ch12_mcmc.py (M): the hprice and yankees anchors, `bayes: regress`, the t-errors model.
4. ch11_posterior_simulation.py (S): conjugate closed forms.
5. ch16_model_comparison.py (M): `bmaregress` vs `sp.bma` 🎲; the LASSO runs on the sp side
   only.
6. ch13_hierarchical.py (S–M): rats `mixed` and `bayes: mixed`.
7. ch19_volatility.py and ch18_state_space.py (S): the MLE anchors; the rest documented.
8. ch15_mixtures.py and ch20_multivariate_ts.py (S–M): `fmm`, `qreg` and VAR anchors; the
   two BVARs with `sp.bvar` (StatsPAI 1.48.0).
