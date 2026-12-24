# Porting plan: Train, *Discrete Choice Methods with Simulation*

Status: done (2026-12-25, StatsPAI 1.62.0): 41 results, all ✅ (see the book's README). Where the
port departs from this plan: the multinomial probit (ch05) is covered, because `sp.mprobit` exists
(numerical integration, parameterised as `cmmprobit`); `cmmprobit` does not converge on it, so
the do-file maximises the exact likelihood in Mata. Exercises 1(c)–(f) use `clogit` with constructed constants and interactions on the
Stata side (the same model as `cmclogit`). `nlogit` needs tight tolerances (its defaults stop
early in ex4_3). Ch10: Stata `mixlogit` from its default start ends on the negative-SD branch at
a lower maximum; the reference is its rerun with the SDs made positive. ex5_2 and ex5_4 (seed 21,
new-data shares) and ch12 are not covered. Kenneth Train's textbook on logit, GEV, probit and mixed logit models
(2nd ed., 2009). The port covers Train's four exercises for the book (multinomial logit, nested
logit, multinomial probit, mixed logit), as written up in R by Train and Croissant, and Train's
own Matlab code for mixed logit by maximum simulated likelihood and by hierarchical Bayes.

## Scope

- **Book's code.** There are two sources:
  - `original/mlogit/`: Train's four exercises in R, from the vignettes of the `mlogit` package:
    - `inst/doc/e1.mlogit.R` (121 lines);
    - `e2.nlogit.R` (84 lines);
    - `e3.mxlogit.R` (171 lines);
    - `e4.mprobit.R` (63 lines);
    - the `.qmd` files are the same code with the text.
  - Train's Matlab programs:
    - `original/mxlmsl/`: mixed logit by maximum simulated likelihood. `mxlmsl.m` holds the
      specification, `doit.m` the estimation; `myrunKT.out` is Train's own output.
    - `original/mxlhb/`: mixed logit by hierarchical Bayes, with the same layout and the same
      data.
- **Data module:** `dcm_data.py`. It reads five data sets:
  - `read("vehicle")` (4,452 rows = 1,484 choice situations × 3 alternatives, 100 persons);
  - `read("Heating")` (900 × 21, wide);
  - `read("HC")` (250 × 18, wide);
  - `read("Electricity")` (4,308 × 26, wide);
  - `read("Mode")` (453 × 9, wide).
- **Planned scripts:** 6 chapter scripts with 38 examples. 29 can be checked against Stata
  exactly; 9 cannot be compared.
- **Out of scope:**
  - Chapters 1–2, 7–9, 11, 13 and 14 have no code or data from Train. They are theory,
    numerical maximisation, drawing from densities, individual-level parameters, endogeneity
    and EM.
  - Plots.
  - Train's `flexcodes.zip`, which belongs to a 2016 paper, not the book.

## Chapter plan

Exercise *k* of Train's problem sets belongs to a chapter of the book: exercise 1 to Chapter 3
(logit), exercise 2 to Chapter 4 (GEV), exercise 4 to Chapter 5 (probit) and exercise 3 to
Chapter 6 (mixed logit). The scripts use the book's chapter numbers.

All mlogit data are wide. Reshape them to long format, one row per choice situation and
alternative, with `pd.wide_to_long`. The column names are `<var>.<alt>`; Electricity uses
`<var><1-4>`. Keep the alternative order of R's `dfidx`, which sorts the alternatives
alphabetically. This order decides the reference level whenever the R code does not set
`reflevel`.

### ch03_logit.py — Logit (Exercise 1, Heating)

**Original code:** `original/mlogit/inst/doc/e1.mlogit.R`.

**Data:** `read("Heating")`, 900 households and 5 heating systems (`gc gr ec er hp`). The
outcome is `depvar`, with `ic.*` installation cost and `oc.*` operating cost. Long format has
4,500 rows; `idcase` is the choice situation.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1 | conditional logit `depvar ~ ic + oc \| 0` (no alternative constants) | e1:11 | `sp.clogit("chosen ~ ic + oc", data=long, group="idcase")` | `clogit chosen ic oc, group(idcase)` | ✅ |
| ex3_1_share_<alt> | mean predicted probability per alternative | e1:17 | `predict` of the fit, averaged by alternative | `predict p, pr` then `tabstat p, by(alt)` | ✅ scalars |
| ex3_1_wtp | `coef(oc)/coef(ic)` | e1:22 | `sp.nlcom` (or the ratio of `params`) | `nlcom _b[oc]/_b[ic]` | ✅ |
| ex3_2 | model in lifecycle cost `lcc = ic + oc/0.12` | e1:26-29 | `sp.clogit` | `clogit chosen lcc, group(idcase)` | ✅ |
| ex3_2_lr | LR test of ex3_1 against ex3_2 | e1:30 | `2*(llf1-llf2)` from the two fits (no `sp.lrtest`) | `lrtest` | ✅ scalar |
| ex3_3 | alternative constants, `reflevel="hp"` | e1:35 | `sp.clogit` with 4 alternative dummies (`hp` omitted) | `cmclogit chosen ic oc, basealternative(hp)` after `cmset idcase alt` | ✅ |
| ex3_3_share_<alt>, ex3_3_wtp, ex3_3_r | shares, `oc/ic`, its inverse (the implied discount rate) | e1:41-48 | as above | `predict`, `nlcom` | ✅ |
| ex3_4 | same model with reference level `gr` | e1:53 | constants recoded | `cmclogit ..., basealternative(gr)` | ✅ |
| ex3_5 | `oc + I(ic/income)` with constants (reference = first alternative in sorted order, `ec`) | e1:57 | `sp.clogit` | `gen icinc = ic/income`; `cmclogit chosen oc icinc, basealternative(ec)` | ✅ |
| ex3_6 | `oc + ic \| income`: income interacted with each alternative, `reflevel="hp"` | e1:62 | `sp.clogit` with alternative × income dummies | `cmclogit chosen oc ic, casevars(income) basealternative(hp)` | ✅ |
| ex3_6_lr, ex3_6_wald | LR and Wald tests of ex3_3 against ex3_6 | e1:67-68 | LR from log likelihoods; Wald with `sp.test` on the income terms | `lrtest`; `test` | ✅ scalars |
| ex3_6_score | score test | e1:69 | no StatsPAI function | no built-in Stata command | ⛔ document |
| ex3_7_share_<alt> | probabilities computed by hand from `X b`, equal to the fitted shares | e1:73-90 | numpy from `params` | `predict` | ✅ (same as ex3_3) |
| ex3_8_share_<alt> | shares after a 10% cut in `ic` of `hp` | e1:95-97 | `predict` on the modified data | modify `ic`, `predict p, pr` | ✅ scalars |
| ex3_9_share_<alt> | shares with a new 6th alternative (`ec` with `ic+200`, `oc*0.75`) | e1:100-115 | numpy from `params` | Mata/`gen` from `e(b)` | ✅ scalars |

### ch04_gev.py — Nested logit (Exercise 2, HC)

**Original code:** `original/mlogit/inst/doc/e2.nlogit.R`.

**Data:** `read("HC")`, 250 households and 7 alternatives (`gcc ecc erc hpc gc ec er`). The
`icca` and `occa` costs apply only to the cooling alternatives, so set them to 0 elsewhere
(lines 11–16). Build `inc.room`, `inc.cooling` and `int.cooling` as in lines 17–22.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1 | nested logit, nests cooling / other, one common λ, no constants | e2:24-28 | `sp.nlogit(data, y, x=[...], chid, alt, nests=..., common_lambda=True, constants=False)` | `nlogitgen` tree; `nlogit chosen ich och icca occa inc_room inc_cooling int_cooling \|\| type:, base(...) \|\| alt:, noconstant case(id)` with `constraint` equalising the two τ | ✅ |
| ex4_1_t | t of H0: λ = 1, `(iv-1)/se(iv)` | e2:33 | from `params`, `std_errors` | `test` / `nlcom` | ✅ scalar |
| ex4_2_lr | LR test against the plain logit (`nests=NULL`) | e2:38-39 | `sp.clogit` + LR | `clogit`; `lrtest` | ✅ |
| ex4_3 | other nests: central / room | e2:43-46 | `sp.nlogit` | `nlogit` with a new tree | ✅ |
| ex4_3_t, ex4_3_lr | t of λ = 1; LR against the logit | e2:52-53 | as above | as above | ✅ scalars |
| ex4_4_ll1, ex4_4_ll2 | log likelihoods of ex4_1 and ex4_3 | e2:58-59 | `llf` | `e(ll)` | ✅ scalars |
| ex4_5 | ex4_1 with separate λ per nest (`un.nest.el = FALSE`) | e2:64 | `common_lambda=False` | `nlogit` without the constraint | ✅ |
| ex4_5_lr | LR of ex4_1 against ex4_5 | e2:70 | LR | `lrtest` | ✅ |
| ex4_6_ll | three nests, one of them degenerate (`hpc` alone), common λ | e2:76-78 | `sp.nlogit` (a one-alternative nest has λ fixed at 1) | `nlogit` (degenerate branch) | ✅ scalar; see pitfalls |

### ch05_probit.py — Multinomial probit (Exercise 4, Mode)

**Original code:** `original/mlogit/inst/doc/e4.mprobit.R`.

**Data:** `read("Mode")`, 453 commuters and 4 modes (`car carpool bus rail`); `cost` and `time`
vary by alternative.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1 | multinomial probit, GHK with R = 100, seed 20 | e4:14-19 | **no StatsPAI function** for classical (simulated ML) multinomial probit; `sp.bayes_mnprobit` is Bayesian | `cmmprobit choice cost time` (GHK, Halton) | ⛔ StatsPAI gap |
| ex5_1_cov | the error covariance `L1 L1'` | e4:23-28 | — | `estat covariance` | ⛔ |
| ex5_2 | same model with seed 21: the estimates move with the draws | e4:33-38 | — | — | ⛔ |
| ex5_3_share_<alt>, ex5_4_share_<alt> | predicted shares; shares when the car's cost doubles | e4:42-57 | — | `predict` | ⛔ |

If StatsPAI gains a GHK multinomial probit, check it against `cmmprobit` with draws matched as
far as both allow. Until then, record the exercise as a gap.

### ch06_mixed_logit.py — Mixed logit (Exercise 3, Electricity)

**Original code:** `original/mlogit/inst/doc/e3.mxlogit.R`.

**Data:** `read("Electricity")`: 4,308 choice situations from 361 people (`id`), 4 contracts.
Each has `pf` (price), `cl` (contract length), `loc` (local), `wk` (well-known), `tod`
(time-of-day) and `seas` (seasonal). Add `chid = 1..4308` as in line 9.

The R code uses `R = 100` Halton draws and `panel = TRUE` (the same draws for all choices of a
person), starting from the values in `strt`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1 | all six coefficients normal, uncorrelated, panel | e3:17-36 | `sp.mixlogit(long, y="chosen", chid="chid", x_random=[pf, cl, loc, wk, tod, seas], panel_id="id", n_draws=100, halton_burn=15, halton_shift=False, robust=False)` | `mixlogit chosen, rand(pf cl loc wk tod seas) group(chid) id(id) nrep(100) burn(15)` (**SSC `mixlogit`, not installed: `ssc install mixlogit`**) | ✅ checkable to optimizer precision when the draws match (see pitfalls) |
| ex6_1_wtp | `coef(cl)/coef(pf)` | e3:41 | ratio of `params` | `nlcom` | ✅ |
| ex6_1_neg_cl, ex6_1_neg_pf | share of people with a negative coefficient, `Φ(-b/s)` | e3:46-51 | `scipy.stats.norm.cdf` of `params` | `di normal(-_b[...]/_b[...])` | ✅ scalars |
| ex6_2 | `pf` fixed, the other five normal | e3:57-76 | `x_fixed=["pf"]` | `mixlogit chosen pf, rand(cl loc wk tod seas) ...` | ✅ |
| ex6_3 | `wk` uniform, the rest normal | e3:82-101 | **no uniform distribution** in `sp.mixlogit` (only normal, lognormal, triangular) | `cmxtmixlogit` has `random(wk, uniform)`; SSC `mixlogit` has no uniform | ⛔ StatsPAI gap |
| ex6_4 | `tod`, `seas` lognormal (sign flipped, `opposite=`), `wk` uniform | e3:109-133 | lognormal exists; uniform does not | `cmxtmixlogit` | ⛔ (because of `wk`) |
| ex6_5 | ex6_4 with correlated coefficients; LR, Wald and score tests against ex6_4 | e3:143-165 | `correlated=True` exists; uniform does not | `cmxtmixlogit ..., ` correlated | ⛔ |

### ch10_simulation_estimation.py — Mixed logit by maximum simulated likelihood (Train's mxlmsl)

**Original code:** `original/mxlmsl/mxlmsl.m`. The specification is at lines 100–166, the
draws at 170–215, and `doit.m` does the estimation. `myrunKT.out` holds Train's results:
log likelihood −1306.9376 and the coefficient table at lines 167–201.

**Data:** `read("vehicle")`: 100 persons, 1,484 choice situations, 3 vehicles each. The columns
are those of `VEHICLE_COLUMNS`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_1 | random coefficients: lognormal for `neg_price`, `neg_opcost`, `range` (`IDV` dist 2); normal for `electric`, `hybrid` (dist 1). Fixed: `high_perf`, `med_hi_perf`. Panel by person. | mxlmsl.m:121-166 | `sp.mixlogit(veh, y="chosen", chid="situation", panel_id="person", x_random=[...5...], x_fixed=["high_perf","med_hi_perf"], random_dist={"neg_price":"lognormal", "neg_opcost":"lognormal", "range":"lognormal"}, n_draws=100, halton_burn=15, halton_shift=False, robust=False)` | `mixlogit chosen high_perf med_hi_perf, rand(electric hybrid neg_price neg_opcost range) ln(3) group(situation) id(person) nrep(100) burn(15)` (`ln(#)` makes the *last* # variables of `rand()` lognormal) | ✅ vs Stata; against Train's `myrunKT.out` only ⚠️, because his 100 MLHS draws differ |
| ex10_1_ll | log likelihood at the maximum | myrunKT.out:167 | `llf` | `e(ll)` | ✅ |

### ch12_bayesian.py — Mixed logit by hierarchical Bayes (Train's mxlhb)

**Original code:** `original/mxlhb/mxlhb.m`: the specification is at lines 61–254 and the
sampler in `hbmcmc.m`, `nextB.m`, `nextA.m` and `nextD.m`. `myrunKT.out` holds the posterior
means and standard deviations of `A` and `D`, and their correlations.

**Data:** `read("vehicle")`, same model as ex10_1 but with a full covariance `D` (`FULLCV=1`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_1 | Gibbs and Metropolis sampler for `A` (means), `D` (covariance) and the individual `β_n` | mxlhb.m, hbmcmc.m | **no StatsPAI function** for hierarchical-Bayes mixed logit | `bayes:` does not support `cmmixlogit`/`mixlogit` (checked); a `bayesmh` evaluator would be a project of its own | ⛔ gap: record and skip, or port only if StatsPAI adds it |

## Book-specific pitfalls

- **Matching simulation draws.** The SSC package `mixlogit` uses Halton draws with
  `burn(15)`. The `sp.mixlogit` docstring says that `halton_burn=15, halton_shift=False`
  reproduces those draws, so the two simulated likelihoods are the same function. Do the same
  with `nrep()` = `n_draws`. Without this, Stata and StatsPAI differ by simulation error,
  which is not a bug.
  - Install it first: `ssc install mixlogit`.
  - `cmmixlogit` and `cmxtmixlogit` use other draw sequences (Hammersley/Halton with their own
    rules), so use them only where `mixlogit` cannot fit the model.
- **Standard errors.** `sp.mixlogit` defaults to `robust=True`; `mixlogit` defaults to OIM.
  Pass `robust=False`, or add `vce(robust)` on the Stata side.
- **Lognormal sign.** Train and `mixlogit ln()` model a positive coefficient `exp(b + s z)`;
  the vehicle data already store `-price` and `-opcost` for this reason. For `tod` and `seas`
  in ex6_4, R's `opposite=` flips the sign of the variables. Do the same before fitting.
- **Sign of the standard deviation.** The `s` parameters (`W` in Train's output) are
  identified only up to sign. Compare `abs()`, or normalise the sign on both sides, and say so
  in `PARITY_NOTES`.
- **Starting values.** The R code passes `start = strt` because the likelihood is multimodal.
  If `sp.mixlogit` and `mixlogit` stop at different optima, give both the same starting values
  rather than changing tolerances.
- **Nested logit.**
  - Stata `nlogit` estimates the RUM-consistent model by default.
  - mlogit's default is not certain. Before trusting the coefficients, compare the log
    likelihood of ex4_1 with the vignette's printed value (`e2.nlogit.qmd`).
  - In ex4_6 a single-alternative nest shares the common λ. Under RUM-consistency it cancels,
    and Stata may report "degenerate branch". Check that the log likelihoods agree.
- **Regressor order.** Put the formula terms in the order of the Stata varlist (repo rule).
  `cmclogit` puts the alternative constants after the alternative-specific variables.

## StatsPAI gaps found while planning

- No classical multinomial probit (GHK simulated ML), the equivalent of Stata `cmmprobit` and
  R `mlogit(probit=TRUE)`. This blocks ch05 entirely.
- `sp.mixlogit` has no `uniform` (and no truncated normal or S_B) mixing distribution. Stata
  `cmxtmixlogit` and R mlogit have uniform. This blocks ex6_3–ex6_5.
- No score (LM) test after `clogit`/`mixlogit` (R `scoretest`).
- No hierarchical-Bayes mixed logit (Train Ch. 12; R `bayesm::rhierMnlRwMixture`). It is
  shared with the Rossi–Allenby–McCulloch book.
- No `lrtest` helper. LR statistics are computed by hand from `llf`, which is fine but worth a
  convenience function.

## Suggested order

1. ch03 (S): 13 ✅, all deterministic.
2. ch04 (M): nested logit set-up and the Stata tree syntax.
3. ch10 (M): one big model; get the draws to match first.
4. ch06 (M): ex6_1, ex6_2 and the derived numbers; document ex6_3–6_5.
5. ch05 and ch12 (S): markdown cells that state the gap, until StatsPAI gains the functions.
