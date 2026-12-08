# Porting plan: Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*

Status: done (2026-12-08, StatsPAI 1.47.0): 5 chapter scripts (Chapters 2, 3, 4, 5, 7), 34 compared, 27 ✅, 0 ⚠️, 0 ❌, 7 🎲. Two hierarchical fits are shown but not compared (Stata's `bayes: melogit` did not mix; `bayes: mixed` with 14 random coefficients did not finish); see the README. A textbook on Bayesian methods for marketing data (hierarchical
choice models, multivariate probit, scale usage, simultaneity). Its code is the R package
bayesm. The port re-runs the package's real-data examples, and the examples of the functions
that the chapters cite, with StatsPAI and Stata.

## Scope

- **The book's code is bayesm 3.1-7** (CRAN, Date 2025-11-09). It is in `original/`:
  - `man/*.Rd` has 67 help pages, and their `\examples{}` blocks are the book's examples;
  - `vignettes/bayesm_Overview_Vignette.Rmd` (679 lines);
  - `vignettes/Constrained_MNL_Vignette.Rmd` (297 lines);
  - `DESCRIPTION` and `NEWS.md`.
  - There are no chapter scripts. The man pages cite "Chapter N, *Bayesian Statistics and
    Marketing*" for Chapters 2–7, and this plan follows those numbers.
- **Edition: the bayesm 3.1-7 data serve the book's 2nd edition (2024).** The README catalogue
  lists the 1st edition (2005), whose examples were written for bayesm 2.x; `original/NEWS.md`
  lists what has changed since.
  - The man pages give chapter numbers without an edition. The numbers match the 1st-edition
    table of contents (Ch 3 Linear models, Ch 4 Unit-level models, Ch 5 Hierarchical models,
    Ch 6 Model choice, Ch 7 Simultaneity).
  - Before naming the scripts, check them against the 2nd edition's table of contents. If
    the chapters were renumbered, keep the file names from this plan and give the
    2nd-edition chapter in each script's header cell.
- **Data module:** `bsm_data.py`. `read(name)` returns one table, or a dict of tables. The 9
  data sets:

  | Data set | Size | Contents |
  |---|---|---|
  | `Scotch` | 2218×21 | 0/1 columns, one per brand |
  | `bank` | dict | `choiceAtt` 14,799×16 (id, choice, 14 attributes); `demo` 946×4 |
  | `camera` | list | 332 respondents, each a dict with `y` (16 choices) and `X` (80×10) |
  | `cheese` | 5555×4 | RETAILER, VOLUME, DISP, PRICE; 88 retailers |
  | `customerSat` | 1811×10 | q1–q10 |
  | `detailing` | dict | `counts` 23,000×4 (id, scripts, detailing, lagged_scripts); `demo` 1000×4 |
  | `margarine` | dict | `choicePrice` 4470×12 (hhid, choice, 10 prices); `demos` 516×8 (hhid, Income, Fs3_4, Fs5., Fam_Size, college, whtcollar, retired) |
  | `orangeJuice` | dict | `yx` 106,139×19; `storedemo` 83×12 |
  | `tuna` | 338×30 | WEEK, MOVE1–7, …, LPRICE1–7 (cols 16–22), LWHPRIC1–7 (cols 23–29), FULLCUST |

- **Planned scripts:** 5 chapter scripts, 35 examples.
  - ✅ 19 can be checked exactly: data summaries, closed-form posteriors, MLEs and 2SLS.
  - 🎲 8 are MCMC results, compared within Monte Carlo error.
  - ⛔ 8 cannot be compared.
- **Parity of MCMC results.** No draw sequence can be reproduced across bayesm, NumPy and
  Stata, so every 🎲 compares posterior means and standard deviations within Monte Carlo
  error. Use a tolerance of about 4 × MCSE (from `sp.mcmc.mcmc_ess`, or the MCSE that
  `bayesstats summary` reports in Stata).
  - `tools/compare.py` cannot do this yet: `PARITY_MC` handles only p-value-type scalars and
    grids. Until it gains an MCSE tolerance, record these examples as ⚠️ in `PARITY_NOTES`,
    with both MCSEs.
  - The bayesm results themselves are not a parity target. Quote them only as a sanity check.
- **Out of scope:**
  - The pure random-number utilities: `rdirichlet`, `rwishart`, `rtrun`, `rmvst`, and the
    `lnd*` densities.
  - `rhierMnlDP`, `rDPGibbs`, `rhierLinearMixture`, `rivDP` and `rmixGibbs`: Dirichlet-process
    and mixture variants that StatsPAI does not have. They are listed as gaps.
  - `logMargDenNR` (Ch 6): a Newton–Raftery marginal-density estimate from draws, with no
    matching Stata command.

## Chapter plan

### ch02_regression.py — Ch 2 (conjugate normal regression, `runireg`)

- Original code:
  - `original/vignettes/bayesm_Overview_Vignette.Rmd:316-400` (cheese example);
  - `original/man/runireg.Rd:61-81` (simulated example).
- Data: `read("cheese")`, all 5555 rows; y = log(VOLUME); X = 1, PRICE, DISP (in the
  vignette's order, `model.matrix(~ price + disp)`).
- Prior: the bayesm defaults are betabar = 0, A = 0.01·I, nu = 3 and ssq = var(y).
  - So β | σ² ~ N(0, 100·σ²·I), and σ² ~ nu·ssq/χ²_nu.
  - In StatsPAI: `sp.bayes_regress("lvol ~ price + disp", data=d, model="conjugate",
    prior_mean=0, prior_var=100, sigma2_prior=(3, 3*ssq))`. Check in the docstring that
    `prior_var` is scaled by σ², as in bayesm. If it is not, the posterior will differ from
    the book's.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_cor | cor(volume, price), cor(volume, disp) | Overview.Rmd:326-330 | `d[["VOLUME","PRICE","DISP"]].corr()` (scalars) | `correlate VOLUME PRICE DISP` | ✅ |
| ex2_2 | posterior mean and sd of β (closed form) | Overview.Rmd:390-396 | `sp.bayes_regress(..., model="conjugate", ...)` → `.params`, `.std_errors` | Mata: b̄ = (X'X+A)⁻¹(X'y+A·betabar); marginal t posterior | ✅ |
| ex2_2_sig2 | posterior mean of σ² (ν₁s₁²/(ν₁−2)) | Overview.Rmd:375-390 | from the result, or computed in the script | Mata | ✅ |
| ex2_2_lml | log marginal likelihood | — (book Ch 2/6 formula) | `res.log_marginal_likelihood` | Mata, normal–inverse-gamma closed form | ✅ |
| ex2_3_sim | runireg on simulated data (n=200, β=(1,2), σ²=0.25) | runireg.Rd:61-81 | same call | draw in Python with a fixed seed, write CSV, posterior in Mata | ✅ |

### ch03_linear_models.py — Ch 3 (per-unit regressions, `rhierLinearModel`, `rmnlIndepMetrop`, `rbprobitGibbs`, `rsurGibbs`, `rnmixGibbs`)

- Original code:
  - `man/cheese.Rd:29-78`;
  - `vignettes/bayesm_Overview_Vignette.Rmd:456-560` (margarine MNL);
  - `man/rbprobitGibbs.Rd:60-86`, `man/rsurGibbs.Rd:70-105`, `man/rnmixGibbs.Rd:84-124`.
- Data:
  - `read("cheese")`: 88 retailers. y = log(VOLUME); X = 1, DISP, log(PRICE).
  - `read("margarine")`: merge `choicePrice` with `demos` on hhid (4470 rows). There are 10
    alternatives, with the price of each. The demographics are Income and Fam_Size (merged
    columns 13 and 16, Overview.Rmd:485).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_q | quantiles of VOLUME, DISP, PRICE | cheese.Rd:30-33 | `np.quantile(..., method="linear")` (R type 7) | Mata type-7 quantile (not `_pctile`; see pitfalls) | ✅ |
| ex3_2 | OLS for each of the 88 retailers (`lsfit`) | cheese.Rd:36-64 | loop `sp.regress("lvol ~ DISP + lprice", data=g)` | `statsby _b, by(RETAILER): regress lvol DISP lprice` | ✅ (report the coefficient means and a few retailers) |
| ex3_3 | hierarchical linear model, R=2000, seed 66 | cheese.Rd:66-77 | `sp.bayes_mixed("lvol ~ DISP + lprice", data=d, group="RETAILER", random=["DISP","lprice"])` | `bayes: mixed lvol DISP lprice \|\| RETAILER: DISP lprice, covariance(unstructured)` | 🎲 sp vs Stata (not vs bayesm; see pitfalls) |
| ex3_4_mle | MNL MLE on margarine (10 alts, prices + demographics × alt) | Overview.Rmd:466-490 | `sp.clogit` on long data (one row per alternative) | `clogit choice price i.alt i.alt#c.Income i.alt#c.Fam_Size, group(obs)` or `cmclogit` | ✅ |
| ex3_4 | `rmnlIndepMetrop` posterior, R=1e4 | Overview.Rmd:520-535 | `sp.bayes_regress(..., model="mlogit")` only if it takes alternative-specific prices; otherwise no StatsPAI function | `bayes, prior({choice:}, normal(0,100)): clogit ...` | 🎲 if sp supports conditional-logit data; otherwise ⛔ (gap) |
| ex3_5 | binary probit Gibbs (simulated) | rbprobitGibbs.Rd:60-86 | `sp.bayes_regress(..., model="probit", prior_var=100)` | `bayes, prior({y:}, normal(0,100)): probit y x*` | 🎲 (data drawn in Python) |
| ex3_6 | SUR Gibbs (simulated, 2 equations) | rsurGibbs.Rd:70-105 | `sp.bayes_sur([f1, f2], data=d)` | `bayesmh (y1 x1*) (y2 x2*), likelihood(mvnormal({Sigma,m}))` + `iwishart` prior | 🎲 |
| ex3_7 | mixture of multivariate normals | rnmixGibbs.Rd:84-124 | no StatsPAI function (`sp.bayes_mixture` is univariate regression only) | none (`bayes: fmm` is not supported) | ⛔ |

### ch04_unit_level.py — Ch 4 (multivariate probit, multinomial probit, nonhomothetic logit)

- Original code: `man/Scotch.Rd:23-65`, `man/rmnpGibbs.Rd:73-118`, `man/llnhlogit.Rd:49-59`.
- Data: `read("Scotch")`, 2218×21 (one 0/1 column per brand).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_means | purchase frequency of each brand | Scotch.Rd:24-27 | `d.mean()` | `tabstat _all, s(mean)` | ✅ |
| ex4_2 | `rmvpGibbs` on Scotch: 21 intercept-only equations, R=2000; reports β_j/√σ_jj and the correlation matrix | Scotch.Rd:30-62 | `sp.bayes_mvprobit([f"{b} ~ 1" for b in brands], data=d)` | none: `bayes:` does not support mvprobit, SSC `mvprobit` is not installed, and GHK with 21 equations is not feasible | ⛔ document only; report the sp values |
| ex4_2_marg | marginal probits per brand (identified intercepts) | — (anchor) | `sp.probit(f"{b} ~ 1", data=d)` × 21 | `probit <b>` | ✅ (intercept = Φ⁻¹(mean); anchors ex4_2) |
| ex4_3 | `rmnpGibbs` (simulated MNP) | rmnpGibbs.Rd:73-118 | `sp.bayes_mnprobit(...)` | none (`bayes:` does not support cmmprobit) | ⛔ |
| ex4_4 | nonhomothetic logit log-likelihood | llnhlogit.Rd:49-59 | no StatsPAI function | none | ⛔ |

### ch05_hierarchical.py — Ch 5 (hierarchical MNL, binary logit, negative binomial, linear)

- Original code:
  - `man/margarine.Rd:57-136`, `man/bank.Rd:53-117`, `man/detailing.Rd:36-116`;
  - `man/orangeJuice.Rd:65-133`, `man/customerSat.Rd:33-39`, `man/rscaleUsage.Rd:93-104`;
  - `vignettes/bayesm_Overview_Vignette.Rmd:564-679` (camera);
  - `vignettes/Constrained_MNL_Vignette.Rmd:169-297`.
- Data:
  - `read("margarine")`:
    - brands 1–5 and 7; choices recoded to 1..6;
    - only households with ≥5 purchases (margarine.Rd:75-90);
    - X = log prices with brand intercepts (`createX`, base 1).
  - `read("bank")`: 946 respondents, 14,799 binary choices. Z = 1 plus three demeaned
    demographic columns.
  - `read("orangeJuice")`:
    - brand 1 only;
    - y = logmove; X = 1, log(price1..price11), deal, feat;
    - Z = 1 plus the 11 demeaned storedemo columns.
  - `read("detailing")`; `read("customerSat")`; `read("camera")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_tab | table of choices; mean prices; demographic quantiles (margarine) | margarine.Rd:58-68 | pandas | `tabulate`, `tabstat`, Mata quantiles | ✅ |
| ex5_2 | `rhierMnlRwMixture` on margarine, R=20000, keep 5 | margarine.Rd:70-136 | no StatsPAI function (hierarchical Bayes MNL) | none (no Bayesian mixed logit; `cmmixlogit` is classical) | ⛔ |
| ex5_3 | `rhierMnlRwMixture` on camera, ncomp=1, R=1e4; and with the sign-constrained price | Overview.Rmd:630-679; Constrained.Rmd:195-297 | no StatsPAI function | none | ⛔ |
| ex5_4_tab | bank summaries (choice table, attribute tables, demographic means) | bank.Rd:53-62 | pandas | `tabulate`, `tabstat` | ✅ |
| ex5_4 | `rhierBinLogit` on bank, R=10000, keep 20 | bank.Rd:64-117 | `sp.bayes_mixed(..., family="logit", group="id", random=[14 attributes])` with attribute×demographic interactions as fixed effects (β_i = Δ'z_i + u_i) | `bayes: melogit choice <attrs> <attr×demo> \|\| id: <attrs>, covariance(unstructured)` | 🎲 sp vs Stata; long run (14 random slopes); see pitfalls |
| ex5_5_q | quantiles of the yx and storedemo columns (orangeJuice) | orangeJuice.Rd:66-74 | numpy, type 7 | Mata | ✅ |
| ex5_5_ols | OLS for each store, brand 1 (anchor) | orangeJuice.Rd:77-99 | loop `sp.regress` | `statsby _b, by(store): regress` | ✅ |
| ex5_5 | `rhierLinearModel` on orangeJuice brand 1 with Z | orangeJuice.Rd:100-112 | `sp.bayes_mixed` with Z×X interactions as fixed effects and 14 random slopes | `bayes: mixed ... \|\| store: ..., covariance(unstructured)` | 🎲 sp vs Stata |
| ex5_6 | `rhierNegbinRw` on detailing, R=10000 | detailing.Rd:48-95 | no StatsPAI function (`bayes_mixed` families are normal, logit, poisson) | `bayes: menbreg` exists | ⛔ (gap on the StatsPAI side) |
| ex5_6_mle | pooled negative binomial MLE (anchor): scripts on detailing and lagged_scripts | — | `sp.nbreg` | `nbreg scripts detailing lagged_scripts` | ✅ |
| ex5_7_tab | customerSat frequency tables | customerSat.Rd:33-36 | pandas | `tabulate` | ✅ |
| ex5_7 | `rscaleUsage` on customerSat (k=10) | rscaleUsage.Rd:93-104 | no StatsPAI function | none | ⛔ |

### ch07_simultaneity.py — Ch 7 (Bayesian IV, `rivGibbs`)

- Original code: `man/tuna.Rd:40-88`, and `man/rivGibbs.Rd:74-111` for the simulated example.
  rivGibbs.Rd cites Chapter 5; tuna.Rd cites Chapter 7.
- Data: `read("tuna")`, 338 weeks.
  - share = MOVE / mean(FULLCUST); y = log(share_j / share_outside), with the outside share
    computed over all 7 brands.
  - Stack brands 1–4 (1352 rows). x = LPRICE_j. w = intercept plus brand dummies 1–3.
    Instrument: LWHPRIC_j.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_q | quantiles of MOVE1–MOVE4 | tuna.Rd:41-44 | numpy, type 7 | Mata | ✅ |
| ex7_2 | 2SLS anchor for the price coefficient | — (classical counterpart of tuna.Rd:47-76) | `sp.ivreg("y ~ b1 + b2 + b3 + (lprice ~ lwhprice)", data=s)` | `ivregress 2sls y b1 b2 b3 (lprice = lwhprice)` | ✅ |
| ex7_2_ols | OLS of y on lprice + brand dummies | — | `sp.regress` | `regress` | ✅ |
| ex7_3 | `rivGibbs` posterior of β | tuna.Rd:78-82 | `sp.bayes_ivreg("y ~ b1 + b2 + b3 + (lprice ~ lwhprice)", data=s, seed=...)` | `bayesmh (y lprice b1 b2 b3) (lprice lwhprice b1 b2 b3), likelihood(mvnormal({Sigma,m}))` with an `iwishart` prior | 🎲 |
| ex7_4 | `rivGibbs` on simulated data | rivGibbs.Rd:74-111 | `sp.bayes_ivreg` | as ex7_3; data drawn in Python | 🎲 |

## Book-specific pitfalls

- **Edition.** See Scope: the data serve the 2nd edition, and the chapter citations come from
  the man pages. Say this in every script's header cell.
- **The examples sit inside `if(0) { ... }`.** They are not run by `R CMD check`, and some are
  incomplete:
  - `tuna.Rd` and `orangeJuice.Rd` use `R` without setting it. Use R = 10000 and say so.
  - In tuna.Rd:73, `lnwhPrice[1:4]` selects data-frame columns 1–4, which is correct;
    `lnprice[,1:4]` is the same thing.
- **R quantiles are type 7.** Stata's `_pctile` and `centile` use other definitions. Compute
  quantiles in Mata with type-7 interpolation, or compare only the min, max and the exact
  order statistics.
- **Prior parameterisation.**
  - bayesm puts the prior on the precision: β ~ N(betabar, A⁻¹), with A = 0.01·I, so the
    prior variance is 100 (times σ² in `runireg`).
  - σ² ~ nu·ssq/χ²_nu is the same as IG(nu/2, nu·ssq/2).
  - Stata's `igamma(a,b)` uses shape and *scale* b. Check the scale-versus-rate convention
    on each side before comparing.
  - `ssq = var(y)` uses the n−1 divisor.
- **Hierarchical linear models with unit-specific error variances.** `rhierLinearModel` gives
  each unit its own τ_i. `sp.bayes_mixed` and `bayes: mixed` use one common residual
  variance. So ex3_3 and ex5_5 compare StatsPAI with Stata on the common-variance model, and
  the bayesm output is not a target. State this in `PARITY_NOTES`.
- **Cheese retailers with no variation in DISP.** cheese.Rd:57-61 handles retailers whose
  DISP has variance 0. Count them before the OLS loop (ex3_2). StatsPAI and Stata must
  both drop DISP for those retailers.
- **createX layout.** `createX(..., base=1)` adds p−1 alternative intercepts and, for each
  demographic, p−1 alternative interactions; alternative 1 is the base. Build the same long
  layout for `clogit`, with the same term order on both sides.
- **margarine recoding.** Keep brands 1–5 and 7; drop rows with choice 6 or >7; recode 7 → 6;
  keep only households with ≥5 rows (margarine.Rd:75-90). Report N and the number of
  households.
- **Scotch identification.** In the multivariate probit only β_j/√σ_jj and the correlations
  are identified. `sp.bayes_mvprobit` must report the same normalisation (check its
  docstring).
- **Run time.** `bayes: melogit` with 14 unstructured random slopes on 14,799 rows (ex5_4)
  and `bayes: mixed` with 14 random slopes (ex5_5) are long jobs: hours, not minutes. Pass
  a long `timeout_ms`, try a short chain first, and consider a reduced set of random slopes.
  Record the reduced version in `PARITY_NOTES` and keep the full one for the record.
- **Seeds.** bayesm uses `set.seed(66)`, which NumPy and Stata cannot reproduce. Data for the
  simulated examples are drawn in NumPy with a fixed seed and written to CSV for Stata.
- **The `camera` object is a list of lists.** `read("camera")` gives 332 respondents, each
  with 16 choices among 5 alternatives (the 5th is "none"). Stack them to long format
  (80 rows per respondent) only for summaries; no estimator in the port uses camera.

## StatsPAI gaps found while planning

- Hierarchical Bayes multinomial logit with a mixture-of-normals heterogeneity prior and
  sign constraints (`rhierMnlRwMixture`; also `rhierMnlDP`): no StatsPAI function.
- Hierarchical negative binomial (`rhierNegbinRw`): no StatsPAI function; `bayes_mixed` has
  no `family="negbin"`.
- Scale-usage model (`rscaleUsage`): no StatsPAI function.
- Mixture of multivariate normals (`rnmixGibbs`, `rDPGibbs`): no StatsPAI function;
  `bayes_mixture` is univariate only.
- Hierarchical linear model with unit-specific error variances (`rhierLinearModel`,
  `rhierLinearMixture`): `bayes_mixed` has no heteroskedastic option.
- Bayesian conditional logit on alternative-specific data (`rmnlIndepMetrop`): check whether
  `bayes_regress(model="mlogit")` takes long-format data with alternative-specific
  regressors. If not, this is a gap.
- Nonhomothetic logit (`llnhlogit`): no StatsPAI function.
- Bayesian IV with a Dirichlet-process error (`rivDP`): no StatsPAI function.
- Tooling (repo, not StatsPAI): `tools/compare.py` has no MCSE-based tolerance for posterior
  means and standard deviations.

## Suggested order

1. ch02_regression.py (S): closed form, 5 ✅. Start here to fix the prior mapping.
2. ch07_simultaneity.py (S–M): 2SLS anchors ✅; the `bayesmh` IV model 🎲 needs care with
   the priors.
3. ch03_linear_models.py (M): OLS loop and clogit ✅; `bayes: mixed`, `bayes: probit` and
   bayesmh SUR 🎲.
4. ch04_unit_level.py (S): summaries and marginal probits ✅; the rest is document-only.
5. ch05_hierarchical.py (L): summaries and anchors ✅; two long Bayesian mixed models 🎲;
   four ⛔ gaps.
