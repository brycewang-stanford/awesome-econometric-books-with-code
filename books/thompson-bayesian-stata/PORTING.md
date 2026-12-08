# Porting plan: Thompson, *Bayesian Analysis with Stata*

Status: done (2026-12-08, StatsPAI 1.47.0): 11 chapter scripts (Chapters 2–12), 49 results
checked against Stata 18: 41 ✅ · 0 ⚠️ · 0 ❌ · 8 🎲 ([`parity/PARITY.md`](parity/PARITY.md)). Where the
port departs from the plan below: MCMC posterior means are compared with `PARITY_MCMC` (Stata
`pmcmc`), not as `_pm` scalars; Chapter 5's artificial chains are drawn by NumPy and read by Stata;
the beta-blocker meta-analysis model (Ch. 5), the Bayesian ordered logit (Ch. 6, printed only),
the salmonella posterior (Ch. 9: `sp.bayes_mixed` refuses one observation per group), the
Cook–Gelman–Rubin validation and Chapter 10's OpenBUGS Bayes factors are not compared; Chapter 10
compares the direct-simulation marginal likelihoods (🎲) and M1's closed form (✅); Chapter 11
compares Poisson age–period and age–cohort fits of the Polish larynx data; Chapter 12's Bayesian
lasso is compared with the book's own Mata sampler (Stata 18 here has no `bayesselect`). See the
book's README for the decisions.

John Thompson's book (Stata Press, 2014) teaches Bayesian computation with
the author's own Stata/Mata samplers (`mcmcrun`, `mhs*`, `gbs*`) and the WinBUGS/OpenBUGS link
(`wbs*`). It predates Stata's `bayesmh` (Stata 14). The port fits the book's models with
StatsPAI's MCMC functions and compares (a) everything that is deterministic exactly and (b)
posterior summaries within Monte Carlo error.

## Scope

- Book's code: `original/bas/do/chapter1.do` … `chapter12.do` (chapter 11 split in a–d),
  `mcmclibrarymata.do` (the Mata library the samplers need), `doall.do`; the author's packages in
  `original/bas/ado/` (`mcmcrun`, `mcmcstats`, `mcmcgeweke`, `mcmcbgr`, `mcmcac`, `mcmcintervals`,
  `mcmccheck`, `mhsnorm`, `mhslogn`, `gbsslice`, `gbsgriddy`, `wbsscript`, `wbsrun`, ...).
- Data module: `bas_data.py` (16 data sets incl. the stored chain `betablocker_mcmc`, 5,000 × 24).
- Planned scripts: 11 (Chapters 2–12; Chapter 1 is two figures), about 70 examples. About 25
  deterministic and ✅ checkable, about 35 MCMC summaries (🎲, see "How to compare MCMC
  output"), about 10 not comparable (⛔: WinBUGS-only models StatsPAI cannot express).
- Out of scope: figures; WinBUGS/OpenBUGS runs as such (OpenBUGS is not on this machine and the
  repo cannot depend on it); timing comparisons (`time` option); Chapter 7's "how to write Mata
  code" material.

## How to compare MCMC output

Stata and NumPy draw different random numbers, so two samplers never give identical posterior
means. Three kinds of comparison, in order of preference:

1. **Deterministic anchors (✅).** For every model also compare what has a closed form:
   - conjugate posteriors (normal–normal, Poisson–gamma, beta–binomial): posterior mean,
     variance and interval in closed form, computed in the do-file with `scalar` arithmetic and in
     Python with `sp.bayes_regress(model="conjugate")` (exact marginal likelihood too) or plain
     arithmetic;
   - the posterior mode under flat priors = the MLE: `sp.poisson`, `sp.logit`, `sp.ologit`,
     `sp.regress`, `sp.multilevel.melogit` vs `poisson`, `logit`, `ologit`, `regress`, `melogit`;
   - log posterior / log likelihood at fixed parameter values (the book's `logpost` programs
     evaluated at the same θ): a scalar on both sides.
2. **Same chain, two summaries (✅).** Write a chain once (either the stored `betablocker_mcmc`
   or a StatsPAI chain saved to CSV), load the same file in Stata, and compare the summaries:
   `mcmcstats` (mean, sd, MCSE, quantiles) vs `sp.mcmc_summary`; `mcmcgeweke` vs
   `sp.geweke_diag`; `mcmcbgr` vs `sp.gelman_rubin`; `mcmcac` vs autocorrelations; ESS
   vs `sp.mcmc_ess`. These are deterministic functions of the draws. Check each statistic's
   definition (batch means vs spectral MCSE, Brooks–Gelman vs Gelman–Rubin) and note
   differences; do not tune.
3. **Two samplers (🎲).** Posterior means from StatsPAI vs Stata 18's `bayesmh` (or the book's
   `mcmcrun`) for the same model and priors: agree within 3·√(MCSE_py² + MCSE_stata²). Use long
   chains (≥ 50,000 draws) so the band is narrow. `tools/compare.py`'s `PARITY_MC` is designed for
   proportions (√(2p(1−p)/R)); posterior means need the MCSE rule above — **ask the user before
   changing `tools/compare.py`**; until then put these in `PARITY_NOTES` and as scalars named
   `..._pm` with the tolerance stated.

The Stata reference for (3) is preferably Stata 18's own `bayesmh`/`bayes:` (deterministic given
`rseed()`, maintained), with the book's `mcmcrun` as a second reference where it runs.

## Chapter plan

### ch02_bayesian_calculations.py — prior × likelihood, regression of blood pressure

Original: `original/bas/do/chapter2.do` (412 lines). Data: `hungarian_all` (294 × 80; blood
pressure and age), `swiss` (123 × 3).

| Example id | What | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec2_2_post | discrete prior × likelihood on a grid (Fig. 2.1) | chapter2.do:1–34 | numpy grid; posterior mean/sd as scalars | the same grid in the do-file (`integ`) | ✅ |
| sec2_4_ols | blood pressure on age (frequentist anchor) | chapter2.do:35–60 | `sp.regress(...)` | `regress` | ✅ |
| sec2_4_conj | normal regression, conjugate prior: closed-form posterior | chapter2.do:63–110 | `sp.bayes_regress(..., model="conjugate", prior_mean=..., prior_var=...)` | matrix algebra in the do-file | ✅ (check the book's prior) |
| sec2_4_mcmc | the same by MCMC (`logpost`, `mcmcrun`) | chapter2.do:110–200 | `sp.bayes_regress(..., model="normal")` | `bayesmh` with the same priors | 🎲 |
| sec2_5_hier | hierarchical vs non-hierarchical (swiss) | chapter2.do:274–412 | `sp.bayes_mixed(..., family="normal")` | `bayesmh` with `{U[group]}` | 🎲; MLE anchor `sp.mixed` vs `mixed` ✅ |

### ch03_metropolis_hastings.py — Poisson counts of polyps

Original: chapter3.do (597). Data: `polyp` (20 × 3).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec3_4_conj | Poisson–gamma: closed-form posterior of λ | chapter3.do:63–130 | arithmetic (Gamma(a+Σy, b+n)) | `scalar` arithmetic | ✅ |
| sec3_4_mh | MH for λ (`mhslogn`) | chapter3.do:131–250 | `sp.bayes_regress("y ~ 1", model="poisson", ...)` (prior on log λ differs from a gamma prior on λ — match the book's prior or note it) | `bayesmh y, likelihood(poisson) prior(...)` | 🎲 |
| sec3_5_scale | proposal scale experiments (acceptance rates) | chapter3.do:265–330 | ⛔ (StatsPAI does not expose the proposal scale of a generic MH sampler) | — | ⛔ |
| sec3_x_mle | Poisson MLE anchor | — | `sp.poisson("y ~ ...", data=polyp)` | `poisson` | ✅ |

### ch04_gibbs_sampling.py — shoulder pain

Original: chapter4.do (599). Data: `shoulder` (24 × 2).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec4_2_gibbs | Gibbs sampler for (α, β, τ) of a normal regression | chapter4.do:15–135 | `sp.bayes_regress(..., model="normal")` (Gibbs) | `bayesmh ..., gibbs` with conjugate priors | 🎲 + MLE anchor ✅ |
| sec4_3_griddy, sec4_4_slice | griddy-Gibbs and slice samplers | chapter4.do:266–420 | ⛔ (no user-selectable sampler) | — | ⛔ (posterior means of the same model are 🎲 via sec4_2) |

### ch05_convergence.py — assessing convergence, beta-blocker meta-analysis

Original: chapter5.do (277). Data: `betablocker` (22 × 4), **`betablocker_mcmc`** (5,000 × 24,
stored chain).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec5_2_sim1..4 | simulated chains with/without drift and autocorrelation | chapter5.do:15–200 | draw the chains in Python (fixed seed) → CSV | the author's `mcmctrace`, `mcmcac`, `mcmcstats` on the CSV | ✅ (same chain, two summaries) |
| sec5_3_stats | summaries of the stored chain | chapter5.do:234–277 | `sp.mcmc_summary(chain)`, `sp.mcmc_ess` | `mcmcstats` on `betablocker_mcmc` | ✅ |
| sec5_3_geweke, sec5_3_bgr | Geweke, Brooks–Gelman–Rubin | chapter5.do | `sp.geweke_diag`, `sp.gelman_rubin` | `mcmcgeweke`, `mcmcbgr` | ✅ (check definitions) |
| sec5_3_meta | binomial random-effects meta-analysis | chapter5.do:234–270 | `sp.bayes_mixed(..., family="logit")` on events/total expanded or grouped (check grouped support) | `bayesmh` / `bayes: melogit` | 🎲; MLE anchor `melogit` ✅ |

### ch06_validating_code.py — ordinal regression and simulation-based validation

Original: chapter6.do (921). Data: generated (ordinal outcomes simulated from the prior).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec6_2_ologit | ordered logit posterior | chapter6.do:100–120 | `sp.bayes_regress(..., model="ologit")` | `bayes: ologit` | 🎲; `sp.ologit` vs `ologit` ✅ |
| sec6_3_cook | Cook–Gelman–Rubin validation (20 replicates) | chapter6.do:253–760 | loop, draws from Python | — | 🎲 (report only) |

### ch07_mata_code.py — logistic random effects (seeds / broomrape)

Original: chapter7.do (589). Data: `broomrape` (21 × 4: seed germination, 2×2 factorial).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec7_2_logit | grouped logistic regression | chapter7.do:20–112 | `sp.bayes_regress("cbind(r, n-r) ~ x1*x2", model="logit")` | `bayes: glm r x1##x2, family(binomial n)` | 🎲; `sp.glm` vs `glm` ✅ |
| sec7_4_re | logistic with plate random effects | chapter7.do:223–380 | `sp.bayes_mixed(..., family="logit", group="plate")` (grouped data: check) | `bayes: melogit` / `bayesmh` | 🎲; `melogit` anchor ✅ |

### ch08_winbugs.py — the same models through WinBUGS; dudongs growth curve; jaw growth

Original: chapter8.do (494). Data: `broomrape`, `dudongs` (27 × 2, nonlinear growth),
`jaw` (20 × 9, repeated measures).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec8_2 | broomrape RE logit (WinBUGS) | chapter8.do:15–55 | as sec7_4 | `bayesmh` | 🎲 |
| sec8_3_dudong | nonlinear growth curve `y = α − β γ^x` | chapter8.do:60–260 | **no Bayesian NLS in StatsPAI**; frequentist anchor `sp.nls` | `nl`; `bayesmh` with a nonlinear `{...}` expression | ✅ NLS anchor; ⛔ posterior |
| sec8_4_jaw | multivariate normal growth (jaw bone) | chapter8.do:267– | ⛔ (no Bayesian MVN with unstructured covariance; `sp.bayes_sur`? check) | `bayesmh` mvnormal | ⛔/🎲 |

### ch09_model_checking.py — salmonella (Poisson, overdispersion)

Original: chapter9.do (428). Data: `salm` (18 × 2), `salmplus`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec9_3_fit | Poisson regression `y ~ log(dose+10) + dose` with observation RE | chapter9.do:14–100 | `sp.bayes_mixed(..., family="poisson", group=obs_id)` | `bayesmh` / `bayes: mepoisson` | 🎲; `mepoisson` anchor ✅ |
| sec9_3_ppp | posterior predictive p-values | chapter9.do:100–200 | `sp.ppc(fit, stat=...)` | `bayesstats ppvalues` | 🎲 |
| sec9_x_mle | Poisson MLE without RE | — | `sp.poisson` | `poisson` | ✅ |

### ch10_model_selection.py — neural tube defects, Bayes factors

Original: chapter10.do (314). Data: generated in the file (counts typed in).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec10_bf_direct | Bayes factor by direct simulation | chapter10.do:17–75 | conjugate marginal likelihoods in closed form | `scalar` arithmetic | ✅ (closed form) |
| sec10_bf_chib | BF by Chib's method / harmonic mean | chapter10.do:95–200 | `sp.bayes_factor(m1, m2, ...)` (check `method` options) | `bayesstats ic`, `bayestest model` | 🎲 |
| sec10_bma | model averaging | chapter10.do:270–314 | `sp.bma` | — | 🎲 |

### ch11_case_studies.py — four case studies

Original: chapter11a.do (larynx cancer, age–period–cohort), chapter11b.do (oman: creatinine
clearance, measurement error), chapter11c.do (gene: microarray, 4,360 genes, mixture),
chapter11d.do (asthma: recurrent events). Data: `larynx`, `oman`, `gene`, `asthma`.

All four are WinBUGS models (APC with random-walk priors, bivariate measurement-error model,
two-component mixture over 4,360 genes, recurrent-event hazard). StatsPAI has no Bayesian APC,
measurement-error or recurrent-event model: ⛔ for the posteriors. Frequentist anchors where
they exist: Poisson APC by `sp.glm` with age/period/cohort factors vs `glm` (✅, with the usual
identification constraint stated); `apcfit` (chapter11a.do:18–45) is user-written — check
whether it is installed before using it. Effort is high and the payoff small: do last or skip.

### ch12_writing_programs.py — Bayesian lasso, diabetes

Original: chapter12.do (401). Data: `diabetes` (442 × 11).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec12_lasso | Bayesian lasso with a prior on λ | chapter12.do:60–200 | `sp.bayes_shrink("y ~ ...", data=d, prior="lasso", lam_prior=(a, b), standardize=True)` | the book's Mata sampler; Stata 18 `bayesselect` if it offers a Laplace prior (check `help bayesselect`) | 🎲 |
| sec12_lasso_fixed | fixed λ | chapter12.do:200–401 | `sp.bayes_shrink(..., lam=λ)` | as above | 🎲 |
| sec12_ols | OLS anchor on standardized data | — | `sp.regress` | `regress` | ✅ |

## Book-specific pitfalls

- **Paths in the do-files** are `data/...`, `temp/...`, `eps/...` and some Windows `data\...`:
  rewrite them to the cache path; never read files that only the book's earlier steps write
  (`temp/*.dta`) unless the Python side writes them first.
- **The author's ado-files must be on the adopath** (`adopath + "../original/bas/ado"`) and
  `do ../original/bas/do/mcmclibrarymata.do` must run first (it defines the Mata functions).
- **Priors.** Match every prior exactly (normal variances vs precisions; WinBUGS `dnorm(0,
  0.001)` is precision 0.001 = variance 1000; `dgamma(a, b)` is rate b). State them in each
  example's markdown.
- **Parameterisation of variances**: the book often samples τ (precision) or log σ; StatsPAI
  reports σ². Convert before comparing; say so.
- **`dudongs.txt`** is WinBUGS list format; `bas_data.read("dudongs")` parses it.
- **Burn-in and thinning** affect MCSE; use the same burn-in in both runs.
- Do not install WinBUGS/OpenBUGS; do not attempt the `wbsrun` steps.

## StatsPAI gaps found while planning

- No generic MCMC sampler for a user-supplied log posterior (Stata `bayesmh, llevaluator()` /
  the book's `mcmcrun`); `statspai.mcmc._core.random_walk_metropolis` exists but is private.
- No Bayesian nonlinear regression (growth curves).
- No Bayesian multivariate normal with unstructured covariance (check `sp.bayes_sur`).
- No Bayesian age–period–cohort, measurement-error or recurrent-event models.
- `tools/compare.py` has no MCSE-based tolerance for posterior means (tooling, not StatsPAI).

## Suggested order

1. `ch05_convergence.py` (S): the stored chain makes the diagnostics fully deterministic.
2. `ch02`, `ch03` (S/M): conjugate closed forms ✅ plus MCMC 🎲.
3. `ch04`, `ch07`, `ch09` (M): Gibbs/RE models with MLE anchors.
4. `ch06`, `ch10`, `ch12` (M).
5. `ch08`, `ch11` (L): mostly ⛔; do last or leave out with a note.

Overall effort: L. Agree the MCMC comparison rule with the user before step 2.
