# Porting plan: Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata* (5th ed.)

Status: **done** (2026-12-13; rerun with StatsPAI 1.62.0 on 2026-12-24): 30 ✅ · 0 ⚠️ · 0 ❌ — see [`README.md`](README.md) and
[`parity/PARITY.md`](parity/PARITY.md). Departures from this plan: example ids are `exN_k`
(the compare tool needs a number after the chapter); the nonlinear example is not covered;
StatsPAI 1.48.0's `sp.mle`, `sp.hetregress` and `sp.probit(robust="opg")` now cover the
user-written likelihoods, the heteroskedastic normal, the bivariate Poisson, `vce(opg)` and
`myrereghet_d0` (its ln σₑ regressor `lnQ` is this port's choice); `mysureg`'s OIM standard errors differ from `sureg, isure`, so
SUR is compared with `sureg, isure`; five d1/d2 evaluators do not run in Stata 18; Chapter
11's equations and Chapter 4–6's cluster variable are this port's choice.

Original plan: A book about writing likelihood evaluators for Stata's `ml`; the port
re-fits the models the evaluators define (normal, probit, logit, Weibull, Cox, random-effects
regression, SUR, bivariate Poisson, a nonlinear normal model) with StatsPAI and checks the
estimates against the same `ml` evaluators run in Stata 18.

## Scope

- Book's code: 76 ado-files and 2 do-files in `original/` (the evaluators `mynormal*`,
  `myprobit*`, `mylogit*`, `myweibull*`, `mycox*`, `myrereg*`, `mysureg*`, `mybipoisson*`,
  `mynonlin_lf`, and the estimation commands built from them), 8 help files. There are **no
  chapter do-files**: the example commands are printed in the book's text. The porting agent
  needs the book (or must reconstruct the examples from the ado-files, as below).
- Data module: `ml5_data.py` (3 own data sets: `donuts`, `tablef7-1`, `tablef13-1wide`). The other
  examples use Stata's shipped data (`sysuse auto`, `webuse cancer`, ...): add them to
  `ml5_data.py` from <https://www.stata-press.com/data/r18/> (`auto.dta`, `cancer.dta`) as
  `hardin-hilbe-glm/glm4_data.py` already does. Do this first.
- Planned scripts: 5 (one per model family, see below), about 35 examples, about 30 checkable
  against Stata. The Stata reference is the book's own evaluators (`ml model lf mynormal_lf ...`)
  plus, where Stata has one, the built-in command fitting the same model (`regress`, `probit`,
  `streg`, `stcox`, `xtreg, mle`, `sureg, isure`). Both should agree to 1e-6; export both.
- Out of scope, and why:
  - Everything about *how* `ml` works (Chapters on methods lf/d0/d1/d2/lf0–lf2, debugging with
    `ml check`, `ml search`, `ml plot`, interactive maximisation, `ml init`, `mlmatsum`,
    writing ado-files, `moptimize`): it is Stata programming, there is nothing to compute in
    StatsPAI. Each distinct *model* those chapters fit is covered once.
  - The "bad" evaluators (`myprobit_bad_*`, `myweibull_bad_*`): they exist to show errors.
  - Survey-data chapter (`svy: mynormal ...`): only if the book's example uses a public svy data
    set; StatsPAI has `sp.survey.svyglm` but no generic svy ML — mark ⛔ unless the model is a GLM.

## Chapter plan

Chapter numbers below follow the 4th edition's layout (1 theory, 2 introduction to `ml`, 3
overview, 4 method lf, 5 lf0–lf2, 6 d0–d2, 7 debugging, 8 initial values, 9 interactive
maximisation, 10 final results, 11 Mata evaluators, 12–14 do-/ado-files and svy, 15 other
examples). **Check them against the 5th edition's table of contents before naming the scripts.**
The scripts are grouped by model, so the numbers only decide file names and example ids.

### ch02_introduction_to_ml.py — normal regression, probit and Weibull by ML

Original code: `original/mynormal_lf.ado` (`args lnf mu lnsigma`), `original/mynormal1_lf.ado`,
`original/mynormal2_lf.ado`, `original/myprobit_lf.ado`, `original/myweibull_lf.ado`,
`original/mynonlin_lf.ado`.
Data: `sysuse auto` (to add), `webuse cancer` (to add).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec2_x_normal | linear regression by ML, `mpg = weight displacement`, `/lnsigma` | mynormal_lf.ado | `sp.glm("mpg ~ weight + displacement", data=auto, family="gaussian", scale=rss/n)`: same β, SEs on the ML scale; lnsigma = ln√(RSS/N) as a scalar | `ml model lf mynormal_lf (mpg = weight displacement) /lnsigma`, `ml maximize` | ✅ checkable (β, SE, N; lnsigma scalar) |
| sec2_x_normal_ols | the same model by OLS, for comparison | — | `sp.regress("mpg ~ weight + displacement", data=auto)` | `regress mpg weight displacement` | ✅ |
| sec2_x_hetnormal | heteroskedastic normal: `lnsigma = price` | mynormal_lf.ado with `(lnsigma: price)` | **no StatsPAI function** (Stata `hetregress, het(price)` is the same model) | `ml model lf mynormal_lf (mpg = weight displacement) (lnsigma: price)`; also `hetregress mpg weight displacement, het(price)` | ⛔ StatsPAI gap |
| sec2_x_probit | probit `foreign = mpg weight` | myprobit_lf.ado | `sp.probit("foreign ~ mpg + weight", data=auto)` | `ml model lf myprobit_lf (foreign = mpg weight)`; `probit foreign mpg weight` | ✅ |
| sec2_x_weibull | Weibull `studytime died = i.drug age` | myweibull_lf.ado (AFT: `leta`, `lgam`) | `sp.survreg("studytime ~ C(drug) + age", data=cancer, event="died", dist="weibull")` (AFT) | `ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma`; `streg i.drug age, d(weibull) time` | ✅ (ln p = lngamma; check sign/scale of the shape parameter) |
| sec2_x_nonlin | `y = θ1 + θ2·X3^θ3` with normal errors | mynonlin_lf.ado | `sp.nls("y ~ {t1} + {t2}*X3^{t3}", data=..., start=...)` (NLS = normal ML for the mean; σ differs by √((N−k)/N)) | the book's `ml model lf mynonlin_lf ...`; `nl (y = {t1}+{t2}*X3^{t3})` | ✅ for θ; SEs differ by the df factor → compare with `nl`, note the ML SE |

Which data set the nonlinear example uses is in the book's text (`mynonlin_lf` refers to `X3`;
probably a Stata example data set). If it cannot be identified, drop the example.

### ch04_ch06_methods.py — the same models through lf/lf0/lf1/lf2/d0/d1/d2

The book refits the Chapter 2 models with each method; every method must give the same
estimates. Port **one** example per model (the analytic-derivative version, `myprobit_lf2`,
`mynormal_lf2`, `myweibull_lf2`), and add a `PARITY_NOTES` line saying the other methods give the
same numbers in Stata. Also the logit: `mylogit_lf`, `mylogit_lf2`, `mylogit_d2` with `sp.logit`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec5_x_logit | logit `foreign = mpg weight` | mylogit_lf2.ado | `sp.logit("foreign ~ mpg + weight", data=auto)` | `mylogit foreign mpg weight`; `logit foreign mpg weight` | ✅ |
| sec5_x_probit_lf2 | probit, analytic Hessian | myprobit_lf2.ado | `sp.probit(...)` | `ml model lf2 myprobit_lf2 (...)` | ✅ |
| sec5_x_normal_lf2 | normal regression, lf2 | mynormal_lf2.ado | as sec2_x_normal | `ml model lf2 mynormal_lf2` | ✅ |
| sec5_x_weibull_lf2 | Weibull, lf2 | myweibull_lf2.ado | as sec2_x_weibull | `ml model lf2 myweibull_lf2` | ✅ |
| sec6_x_robust | `vce(robust)` and `vce(cluster)` versions | myprobit.ado options | `sp.probit(..., robust="robust")` / `cluster=` | `ml ..., vce(robust)` | ✅ |
| sec6_x_opg | `vce(opg)` | — | no `vce="opg"` in `sp.probit` — check `help(sp.probit)`; if absent, ⛔ gap | `ml ..., vce(opg)` | ⛔ unless supported |

### ch11_mata_evaluators.py — Mata evaluators and the bivariate Poisson

Original code: `original/make_mynormal_lf_m.do`, `original/mynormal_m.ado`,
`original/make_lmybipoisson_mlib.do` (Mata `mybipoisson_lf0/lf2`), `original/mybipoisson.ado`,
`original/mybipoisson_p.ado`.
Data: `donuts` (1,753 obs; `miles cubicle bike gym n_stops coffee donuts`).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec11_x_normal_mata | normal regression via `moptimize` | mynormal_m.ado | as sec2_x_normal | `mynormal_m` or `ml model lf mynormal_lf()` (Mata) | ✅ |
| sec11_x_bipoisson | bivariate Poisson (common shock `xi0`) of two counts in `donuts` (which two: book text; likely `donuts` and `coffee`) | mybipoisson.ado, make_lmybipoisson_mlib.do | **no StatsPAI function** for the bivariate Poisson | `mybipoisson (donuts = ...) (coffee = ...)` after running `make_lmybipoisson_mlib.do` | ⛔ StatsPAI gap (Stata side can still be run and reported) |
| sec11_x_bipoisson_univ | the two univariate Poisson start values | mybipoisson.ado lines ~70–80 | `sp.poisson(...)` twice | `poisson y1 x1`, `poisson y2 x2` | ✅ |

### ch15_other_examples.py — Cox, random-effects regression, SUR

Original code: `original/mycox.ado` with `original/mycox1_d0.ado`, `original/mycox2_d0.ado`
(Breslow-type partial likelihood); `original/myrereg.ado` with `myrereg_d0/d1/d2.ado`
(Gaussian RE likelihood, parameters `lns_u`, `lns_e`); `original/mysureg.ado` with
`mysureg_d1.ado`, `mysureg_lf0.ado`, `mysuregc_d2.ado`.
Data: `webuse cancer` (to add); `tablef7-1` (90 obs: Greene's airline cost panel, `i t c q pf lf
lnC lnQ lnPF`); `tablef13-1wide` (20 years × 5 firms of Grunfeld investment: `iGE fGE cGE` ...).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec15_x_cox | Cox `studytime died = i.drug age` (or as the book) | mycox2_d0.ado | `sp.survival.cox("studytime ~ C(drug) + age", data=cancer, event="died", ties="breslow", hazard_ratio=False)` | `mycox ...`; `stset studytime, failure(died)`, `stcox i.drug age, breslow nohr` | ✅ |
| sec15_x_rereg | Gaussian random-effects regression, panel `i` | myrereg_d2.ado | `sp.panel(data, "lnC ~ lnQ + lnPF + lf", entity="i", time="t", method="mle")` | `myrereg lnC lnQ lnPF lf, panel(i)`; `xtreg lnC lnQ lnPF lf, mle` | ✅ (σ_u, σ_e as scalars: exp of `lns_u`, `lns_e`) |
| sec15_x_sureg | SUR by ML (iterated) on Grunfeld wide data | mysureg_d1.ado | `sp.sureg({...}, data=grunfeld, method="iterative")` | `mysureg (iGE fGE cGE) (iWE fWE cWE)` (equations as in the book); `sureg (...) (...), isure` | ✅ (ML SUR = iterated FGLS at convergence; check the covariance divisor) |
| sec15_x_weibull_cmd | `myweibull` command with options | myweibull.ado | as sec2_x_weibull | `myweibull ...` | ✅ |

Variable choices (which regressors in `myrereg`, which firms in `mysureg`) are in the book's text:
use those. `tablef7-1` and `tablef13-1wide` are Greene's tables F7.1 and F13.1.

## Book-specific pitfalls

- **ML vs OLS scale.** `ml` reports the ML σ (divisor N) and OIM standard errors; `sp.regress`
  uses N−k. Do not rescale silently: use `sp.glm(..., scale=rss/n)` (documented: `scale` accepts
  a number) or compare with `regress` and state the factor in `PARITY_NOTES`.
- **Ancillary parameters on the log scale.** `/lnsigma`, `/lngamma`, `lns_u`, `lns_e`,
  `ln_xi0`: export them with `psc` as scalars; compare against `np.log(...)` of the StatsPAI
  quantity. `pex` exports only the first equation by default (`eq()`).
- **Weibull parameterisation.** `myweibull_lf` is the AFT form (`M = (t·e^{-leta})^p`), matching
  `streg, time` and `sp.survreg` (AFT). `streg` without `time` is the PH form: do not mix.
- **Cox ties.** The book's evaluator is the Breslow (Peto) partial likelihood: use
  `ties="breslow"` and Stata `stcox, breslow`; `sp.survival.cox` defaults to Efron.
- **Factor variables.** `i.drug` has base level 1; write `C(drug)` and keep the order of terms
  as in the Stata command (CONTRIBUTING: terms matched by position when names differ).
- **Value labels.** `ml5_data.read()` leaves labels off; `foreign` is 0/1 numeric — good.
- **Stata's own data.** `auto`, `cancer` must come from Stata Press's r18 copies so both sides
  read the same file; never from `sysuse` output written by Stata (CI has no Stata).
- **Running the evaluators in Stata.** The do-file needs `adopath + "../original"` (or copy the
  ado-files to `stata/`), and `do ../original/make_lmybipoisson_mlib.do` before
  `mybipoisson`. Keep `version 18`.

## StatsPAI gaps found while planning (all but the last closed by StatsPAI 1.48.0)

- No generic maximum-likelihood interface (Stata `ml` / `mlexp`): users cannot supply their own
  log-likelihood. `statspai.regression._optim_helpers.ml_fit` exists but is private. This is the
  book's subject; a public `sp.mlexp`/`sp.ml` would make most chapters portable as written.
- No heteroskedastic linear regression (`hetregress`, normal with `lnsigma = zγ`).
- No bivariate Poisson regression (`mybipoisson`).
- Check: OPG variance (`vce(opg)`) in `sp.probit`/`sp.logit`/`sp.poisson`.
- `sp.survreg` has no Gompertz and no PH-metric output for Weibull (only AFT).

## Suggested order

1. Extend `ml5_data.py` with `auto` and `cancer` (S).
2. `ch02_introduction_to_ml.py` (M): normal, probit, Weibull — all ✅ except the
   heteroskedastic normal.
3. `ch15_other_examples.py` (M): Cox, RE regression, SUR — ✅ with built-in Stata references.
4. `ch04_ch06_methods.py` (S): logit + one example per method family.
5. `ch11_mata_evaluators.py` (S): normal via Mata ✅; bivariate Poisson ⛔ (report the gap).

Overall effort: M. Most numbers are standard models; the work is in reconstructing which
example the book runs, since there are no chapter do-files.
