# Porting plan: Blair, Coppock and Humphreys, *Research Design in the Social Sciences* (2023)

Status: done (2026-12-09, StatsPAI 1.48.0): 162 compared, 162 ✅, 0 ⚠️,
0 ❌ (see `parity/PARITY.md` and the book's README). Where the port departs
from the plan below: simulations are drawn once with NumPy (`rdss_sim.py`)
and shared with Stata through CSV, so diagnosands are compared exactly;
redesign grids use a subset of values; 18.10 compares only the coefficient
and bias/RMSE (Stata 18 cannot compute CR2 with a dummy per cluster);
`state.x77`'s two columns are embedded in `rdss_sim.py` (no download);
not covered: 9.3, 16.1, 18.13, 19.1, 19.2, 17.6b.

## Scope

- Book's code, in `original/`:
  - `book/scripts_declarations/declaration_<chapter>.<n>.R` — 72 files, one
    per declaration (1,568 lines). These are the units to port.
  - `book/**/*.qmd` — the chapters (32 files); the R chunks that *diagnose*
    a declaration, redesign it over parameters, and the few real-data
    analyses. `book/scripts/*.R` are plotting and helper scripts.
  - `rdss/R/*.R` — companion helpers used by some declarations
    (`helpers-conjoint-experiments.R`, `helpers-meta-analysis.R`,
    `helpers-experiments-over-networks.R`, `helpers-process-tracing.R`,
    `helpers-regression-discontinuity.R`, `helpers-difference-in-differences.R`,
    `helpers-causal-forests.R`, `helpers-multilevel-regression-poststratification.R`).
- Data module: `rdss_data.py` — `read(name)`, `names()`: `bonilla_tillery`
  (849 × 10), `clingingsmith_etal` (958 × 8), `foos_etal` (8,375 × 5),
  `fairfax` (238 × 10; attribute table only, geometry column is raw R
  objects), `la_voter_file` (1,000 × 4), `lapop_brazil` (10,000 × 10).
- Planned scripts: 14 chapter scripts (one per chapter that has
  declarations), about 140 examples: 72 single-draw estimates (one per
  declaration, ✅ checkable when the estimator exists in Stata), about 50
  diagnosands (✅ checkable: Stata loops over the *same* simulated data sets
  written by Python), about 6 real-data estimates (✅), and about 12
  examples with no Stata or no StatsPAI counterpart (⛔: process tracing,
  Aronow–Samii exposure estimator, Bayesian `stan_glm`, `bbmle` structural
  MLE, causal forests).
- Out of scope: the figures (most of the book's output is ggplot figures of
  diagnosands); `get_rdddr_file_local()` / `get_replication_file()`, which
  load the authors' saved simulation results from Dataverse (R objects, not
  data); Chapters 1, 3, 4, 6, 8, 14, 20–22 (no declarations).

### How the simulations are checked

DeclareDesign draws its data with R's RNG, so Python cannot reproduce the
book's numbers draw for draw, and the book's diagnosands are themselves
Monte Carlo estimates. The repository's rule for random draws applies:

1. **Draw in Python, once, with a fixed seed.** Write a small helper module
   `rdss_sim.py` in the book folder with NumPy versions of the randomizr /
   fabricatr functions the declarations use: `complete_ra`, `block_ra`
   (with `block_prob`, `block_m`), `cluster_ra`, `block_and_cluster_ra`,
   `complete_rs`, `cluster_rs`, `strata_rs`, `reveal_outcomes`, and the
   condition probabilities (`obtain_condition_probabilities`). For each
   declaration, simulate S data sets (S = 500 unless the book uses another
   number; say which) and write them to one long CSV with a `sim` column.
2. **Single draw (`exC_N`)**: StatsPAI on simulation 1; Stata reads the CSV,
   `keep if sim==1`, runs the same estimator; `pex`. ✅
3. **Diagnosands (`exC_N_bias`, `_power`, `_coverage`, `_rmse`, `_meanse`)**:
   StatsPAI estimates on all S data sets; Stata loops over `sim` with a
   book-local `mcrun.ado` (see `books/hansen-econometrics/` or other books
   with Monte Carlo do-files for the pattern; `statsby` is too slow), saves
   estimate / SE / CI per sim, and the do-file computes the same diagnosands
   from them. Inquiry values (the estimand per simulation) are computed in
   Python from the potential outcomes and written to the CSV. ✅ — identical
   data, identical estimators, so these must match to float precision.
4. **Compare with the book's diagnosis** only in the markdown, as context
   ("the book reports power 0.80 from its own 500 draws; ours is 0.79").
   Never tune S or seeds to approach the book's number.

### Default estimator and standard errors (read before porting)

- `declare_estimator(Y ~ Z)` with no `.method` is `estimatr::lm_robust`,
  whose default `se_type` is **HC2** (CR2 with `clusters=`). Stata:
  `regress Y Z, vce(hc2)`; with clusters `regress Y Z, vce(hc2 cluster, dfadjust)`
  (Stata 17+) reproduces CR2 with Bell–McCaffrey df. StatsPAI:
  `sp.regress("Y ~ Z", data=d, vce="hc2")`; for CR2
  `sp.regress(..., cluster="c", vce="CR2")` (CR2 is in the 1.47.0 source;
  confirm the df adjustment matches Bell–McCaffrey).
- `se_type = "stata"` is HC1 / CR1: `vce(robust)` / `vce(cluster c)`.
- `difference_in_means` (estimatr) = Neyman variance (unpooled), equal to
  HC2 OLS without blocks; with `blocks=` it is the block-weighted
  difference in means with block-wise Neyman variances; with `clusters=` it
  is CR2-based. StatsPAI: `sp.difference_in_means(d, "Y", "Z", blocks=..., cluster=...)`.
  Stata reference: unblocked → `regress Y Z, vce(hc2)`; blocked → compute
  block estimates and variances with `by block: regress`/`summarize` and
  combine in the do-file (documented closed form).
- `lm_lin` = OLS with treatment × centred covariates, HC2:
  `sp.lm_lin(d, "Y", "Z", ["X"])`; Stata: centre X, `regress Y i.Z##c.Xc, vce(hc2)`.
- `iv_robust` = 2SLS with HC2: `sp.ivreg("Y ~ 1 + (D ~ Z)", data=d, vce="hc2")`
  (check the formula syntax in `help(sp.ivreg)`); Stata
  `ivregress 2sls Y (D = Z), vce(hc2)` — Stata 18 allows `vce(hc2)` for
  `ivregress`; check, else compute with `ivregress ... , small` + manual HC2
  in Mata and say so.

## Chapter plan

Script names use the book's chapter numbers (2nd half of the declaration id).

### ch02_what_is_a_design.py — Ch. 2
Declarations `declaration_2.1.R` (complete RA, difference in means, PATE
over a sample of 150 from N=1000), `declaration_2.2.R` (block RA on
`history`, blocked difference in means).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1 | DIM on one draw | declaration_2.1.R | `sp.difference_in_means(d, "Y", "Z")` | `regress Y Z, vce(hc2)` | ✅ |
| ex2_1_diag | bias, power, coverage over S draws | what-is-a-research-design.qmd | loop | `mcrun` loop | ✅ |
| ex2_2 | Blocked DIM | declaration_2.2.R | `sp.difference_in_means(d, "Y", "Z", blocks="history")` | block-wise means/variances combined in the do-file | ✅ |
| ex2_2_diag | diagnosands | qmd | loop | loop | ✅ |

### ch05_declaring.py — Ch. 5
`declaration_5.1.R`: `lm_robust(Y ~ 1)` (mean with HC2 SE) — `sp.regress("Y ~ 1", vce="hc2")`, Stata `regress Y, vce(hc2)` ✅; diagnosis ✅.

### ch07_inquiry.py — Ch. 7
`declaration_7.1.R`: model + inquiries only (no estimator). Port: compute
the inquiry values from the simulated potential outcomes (scalars) — no
Stata row (pure arithmetic), state so.

### ch09_answer_strategy.py — Ch. 9 (most real-data examples)
Declarations 9.1–9.7. Data: `read("clingingsmith_etal")` (958 rows:
`views ~ success`), `read("foos_etal")` (8,375 rows: `marked_register_2014`,
`treat`, `ward`, `street`, `weights`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1 | `lm_robust(age ~ 1)` mean age | declaration_9.1.R | `sp.regress("age ~ 1", vce="hc2")` | `regress age, vce(hc2)` | ✅ |
| ex9_2 | `lh_robust` linear hypothesis test on the mean | declaration_9.2.R | `sp.regress(...)` + `sp.lincom`/Wald test (check `help(sp.lincom)`) | `test _cons = <value>` → `r(F)` | ✅ |
| ex9_3 | Bayesian mean, `rstanarm::stan_glm` | declaration_9.3.R | `sp.bayes_regress("age ~ 1", ...)` | `bayes: regress age` (MCMC) | ⛔/🎲 — different samplers and priors; report posterior mean and say why it can't match exactly |
| ex9_4 | `lm_robust(age ~ 1)` with varying true mean | declaration_9.4.R | as ex9_1 | as ex9_1 | ✅ |
| ex9_5 | Real data: `difference_in_means(views ~ success, clingingsmith_etal)` (Table "Analytic standard error estimate") | choosing-answer-strategy.qmd:443–455 | `sp.difference_in_means(read("clingingsmith_etal"), "views", "success")` | `regress views success, vce(hc2)` | ✅ |
| ex9_5_boot | Bootstrapped SE: `resample_data(clingingsmith_etal)` | declaration_9.5.R | `sp.bootstrap` or NumPy resampling with fixed seed; resample indices written to CSV | Stata reads the same indices | ✅ (same resamples) |
| ex9_6 | Weighted vs unweighted DIM with block probs (0.1, 0.8), IPW | declaration_9.6.R | `sp.regress("Y ~ Z", weights="ipw", vce="hc2")` | `regress Y Z [aw=ipw], vce(hc2)` | ✅ (check weight type: lm_robust weights are analytic weights) |
| ex9_7_obs | Real data: `lm_robust(marked_register_2014 ~ treat + ward, weights=weights, clusters=street, data=foos_etal)`; the book reports 2.8 pp | choosing-answer-strategy.qmd:507–525 | `sp.regress("marked_register_2014 ~ treat + C(ward)", data=foos, weights="weights", cluster="street", vce=<CR2>)` | `regress marked_register_2014 treat i.ward [aw=weights], vce(hc2 street, dfadjust)` | ✅ coef; ⚠️ SE until CR2 support in StatsPAI is confirmed |
| ex9_7_ri | Randomization inference under the sharp null, block-and-cluster RA with `block_m = c(71,47,60,48,35,39,63,32,52)` streets per ward; IPW recomputed each draw | declaration_9.7.R | `rdss_sim.block_and_cluster_ra` draws written to CSV; `sp.regress` per draw | Stata loops over the same assignments | ✅ (p-value as share of |est| ≥ observed) |

### ch10_diagnosing.py — Ch. 10
Declarations 10.1–10.4 and `declaration_10a.R` (redesign over
`heteroskedasticity` ∈ {−0.4, 0, 0.4} × `prob_treated` ∈ 7 values;
classical vs HC2 SEs).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_1, ex10_2 | lm_robust DIM, diagnosands | declaration_10.1/10.2 | `sp.regress(vce="hc2")` | `regress, vce(hc2)` | ✅ |
| ex10_3 | Two outcomes, two estimators | declaration_10.3.R | as above | as above | ✅ |
| ex10_4 | Unadjusted vs adjusted (`Y ~ Z + X`) | declaration_10.4.R | as above | as above | ✅ |
| ex10a_grid | 21 designs × {classical, HC2}: coverage | declaration_10a.R | loop | loop | ✅ |

### ch11_redesigning.py — Ch. 11
Declarations 11.1–11.5. `11.1`: `prop.test(table(Y), p=0.5)` (one-sample
proportion test, R's continuity correction by default) →
`sp.prtest(..., p=0.5)` vs Stata `prtest Y == 0.5` — Stata has no
continuity correction; compute R's corrected χ² in the do-file as a closed
form, or export the uncorrected statistic from both and say so. `11.5`:
OLS vs `glm(binomial)` logit/probit on binary outcomes → `sp.logit`,
`sp.probit`, `sp.regress` vs `logit`, `probit`, `regress` ✅. `11.4`:
custom handler (read the file; plan per its content).

### ch12_design_example.py — Ch. 12 (Italian village design)
Declarations 12.1a–12.1d: cluster sampling of villages (`cluster_rs`),
`lm_robust(Y_observed ~ Z, clusters = villages, se_type = "stata")` with
terms `Zpersonal`, `Zsocial` → `sp.regress("Y_observed ~ C(Z)", cluster="villages")`
(CR1) vs `regress Y_observed i.Z, vce(cluster villages)` ✅.

### ch13_designing_in_code.py — Ch. 13
`13.1` (lm_robust), `13.2` (DIM vs OLS with X) ✅.

### ch15_observational_descriptive.py — Ch. 15 (library)
Declarations 15.1–15.6: simple random sampling mean (✅), nonresponse with
response-rate estimator (✅), cluster sampling with `se_type="stata"` (✅),
`glmer` latent variable (15.4: `sp.multilevel.melogit` vs `melogit`,
✅ but Laplace vs adaptive quadrature: use `intpoints(1)` in Stata to match
`nAGQ=1`), 15.5 `lm_robust` handlers (✅), 15.6 MRP (`lmer`/`glmer` +
poststratification: `sp.multilevel.mixed`/`melogit` vs `mixed`/`melogit`,
✅ for the model; poststratified estimate as a scalar ✅).

### ch16_observational_causal.py — Ch. 16 (library)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex16_1 | Process tracing (Bayesian updating over clues) | declaration_16.1a/b.R, `rdss/R/helpers-process-tracing.R` | no StatsPAI function; port the arithmetic in NumPy | none | ⛔ (closed-form arithmetic, report the numbers) |
| ex16_2 | Exact matching (`MatchIt` method="exact") then weighted DIM | declaration_16.2.R | `sp.match(..., method="exact")` if available (check `help(sp.match)`), else stratum weights in pandas | `teffects nnmatch` is not exact-match weighting; compute the ATT weights in the do-file (`bysort X`) | ✅ (closed form) |
| ex16_3_twfe | TWFE `lm_robust(Y ~ D, fixed_effects = ~ units + periods)` | declaration_16.3.R | `sp.regress("Y ~ D | units + periods", ...)` or `sp.feols` (check FE syntax), CR2 by default! | `reghdfe Y D, absorb(units periods) vce(cluster units)` — CR1; use `regress Y D i.units i.periods, vce(hc2 units, dfadjust)` for CR2 | ✅ |
| ex16_3_dcdh | `did_multiplegt` | declaration_16.3.R + `helpers-difference-in-differences.R` | `sp.did_multiplegt(...)` | `did_multiplegt` (SSC, installed) — bootstrap SEs are random: compare the point estimate ✅, SE 🎲 | ✅/🎲 |
| ex16_4 | IV LATE `iv_robust(Y ~ D \| Z)` | declaration_16.4.R | `sp.ivreg` | `ivregress 2sls` | ✅ |
| ex16_5 | RD `rdrobust` (optimal bandwidth and varying bandwidths) | declaration_16.5.R + `helpers-regression-discontinuity.R` | `sp.rdrobust(d, "Y", "X", c=0)` | `rdrobust Y X, c(0)` (installed, 11.1.1) | ✅ |
| ex16_6 | lm_robust (selection on observables) | declaration_16.6.R | `sp.regress` | `regress, vce(hc2)` | ✅ |

### ch17_experimental_descriptive.py — Ch. 17 (library)
17.1 audit experiment DIM ✅; 17.2 interaction `Y ~ Z * D`, term
`Zwhite:D` ✅; 17.3 list experiment DIM ✅; 17.4 list vs direct ✅;
17.5 conjoint AMCE via `cjoint::amce` (OLS of choice on attribute dummies,
clustered by respondent) → `sp.regress("choice ~ C(gender) + C(party) + C(region)", cluster="resp")`
vs `regress choice i.gender i.party i.region, vce(cluster resp)` ✅ (the
conjoint assignment helpers in `rdss/R/helpers-conjoint-experiments.R` must
be ported to `rdss_sim.py`); 17.6 trust game, `lm_robust` ✅.

### ch18_experimental_causal.py — Ch. 18 (library; the longest)
18.1 two-arm (✅); 18.2–18.4 `lm_lin` (✅); 18.5 block-and-cluster RA,
clustered DIM (✅); 18.6 subgroup interaction (✅); 18.7 factorial: six
estimators incl. `subset=` and interaction term (✅); 18.8 encouragement:
`iv_robust` + two `lm_robust` (✅); 18.9a–c placebo-controlled (✅);
18.10 stepped wedge: `lm_robust(Y ~ Z, fixed_effects = ~ periods + units, clusters = units, se_type = "CR2")`
(✅ with CR2 caveat); 18.11 (✅); 18.12 randomized saturation, blocked /
clustered DIM (✅); 18.13 experiments over spatial networks: Aronow–Samii
estimator with a 10,000-permutation matrix on the `fairfax` adjacency
(queen contiguity) — needs polygon geometry, which `rdss_data.py` does not
decode; no StatsPAI or Stata estimator → ⛔ gap.

### ch19_complex.py — Ch. 19 (library)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex19_1 | Causal forest discovery of the best predictor of effect heterogeneity | declaration_19.1.R + `helpers-causal-forests.R` | `sp.causal_forest(...)` | none built in | ⛔ (forest randomness; report) |
| ex19_2 | Structural estimation by `bbmle::mle2` | declaration_19.2.R | `scipy.optimize` with the same likelihood; no StatsPAI MLE wrapper | `ml model lf` with the same likelihood in the do-file | ✅ (same likelihood, same data) |
| ex19_3 | Meta-analysis `metafor::rma` (REML), mu and tau | declaration_19.3.R + `helpers-meta-analysis.R` | `sp.meta_analysis(effects, se, method="REML")` | `meta set es se` + `meta summarize, random(reml)` | ✅ |
| ex19_4 | Multi-site studies: site-level `lm_robust`, then `rma` | declaration_19.4.R | as above | as above | ✅ |

### ch23_integration.py — Ch. 23 (reanalysis, replication, meta-analysis)
23.1a–d: `lm_robust(Y ~ Z)` vs `Y ~ Z + X` reanalysis (✅); read the
files for the rest.

### Real data not used by the chapters' code

`bonilla_tillery` and `la_voter_file`, `lapop_brazil` appear only in the
rdss help pages (`rdss/man/bonilla_tillery.Rd`: `lm_robust(blm_support ~ Z)`).
Add `ex21_bonilla` (Ch. 21, preanalysis plan example) =
`sp.regress("blm_support ~ C(Z)", vce="hc2")` vs `regress blm_support i.Z, vce(hc2)` ✅.

## Book-specific pitfalls

- **lm_robust defaults** (HC2 / CR2 with Bell–McCaffrey df) differ from
  Stata's (HC1 / CR1). Always set the variance explicitly on both sides.
- **Weights.** `lm_robust(weights=)` are analytic weights (WLS); use
  `[aw=]` in Stata, not `[pw=]` (pw changes the SEs).
- **Factor terms.** `term = c("Zpersonal","Zsocial")` refers to R's dummy
  coding of a factor `Z`; the base level is the first level alphabetically
  unless the declaration sets levels. Match the base in Stata (`ib#.Z`).
- **Sampling then assignment order.** Several declarations sample, then
  assign, then reveal; the inquiry may be defined on the population (PATE)
  or the sample (SATE). Compute it at the same step as the R code.
- **`fabricate` and `potential_outcomes()`** create columns `Y_Z_0`,
  `Y_Z_1`; `reveal_outcomes(Y ~ Z)` picks one. Keep the same column names in
  the CSV so the do-files read naturally.
- **Diagnosand definitions.** DeclareDesign's `power` = share of p ≤ 0.05;
  `coverage` uses the estimator's own CI (t-based with the estimator's df,
  e.g. Bell–McCaffrey df for CR2) — compute CI the same way on both sides.
- **`fairfax`** geometry is not decoded; 18.13 needs a polygon reader
  (geopandas) that the repository does not depend on.

## StatsPAI gaps found while planning

- A design-declaration / diagnosis helper (DeclareDesign-like: declare
  model, inquiry, assignment, estimator; diagnose bias, power, coverage).
  The port can do without it (plain loops), but it is the book's subject.
- randomizr-style assignment and sampling functions with condition
  probabilities (`complete_ra`, `block_ra`, `cluster_ra`,
  `block_and_cluster_ra`, `obtain_condition_probabilities`).
- `sp.regress` accepts `vce="CR2"`; confirm its df (Bell–McCaffrey) and
  that `sp.difference_in_means(cluster=)` uses CR2 as estimatr does; if
  not, the clustered ✅ rows above become ⚠️.
- Aronow–Samii exposure-mapping estimator for interference on networks.
- Process-tracing (Bayesian clue updating) helper — low priority.
- Conjoint AMCE helper (`cjoint::amce` with its design-based restrictions).

## Suggested order

1. Write `rdss_sim.py` (randomizr/fabricatr equivalents) and one Monte Carlo
   do-file pattern (`mcrun.ado`) — everything else depends on them (M).
2. ch09_answer_strategy (M): contains the real-data examples (✅ quickly).
3. ch02, ch05, ch10, ch13 (S each): two-arm designs, HC2 vs classical.
4. ch18_experimental_causal (L): many declarations, all OLS/IV-based.
5. ch11, ch12, ch15, ch17 (M each).
6. ch16 (M), ch19 (M), ch23 (S); ch07 (S, no estimator).
