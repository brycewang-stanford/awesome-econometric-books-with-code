# Porting plan: Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.)

Status: done (2026-12-08). Chapters 2, 4–7, 9–20 and 22 are ported (171 results: 156 ✅ · 5 ⚠️ ·
7 ❌ · 3 🎲; see [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md)). The chapter
numbers below are this plan's provisional ones; the scripts follow the book's table of contents.
The plan is kept as written. A Stata Press book on GLMs and their extensions; the port re-fits the
examples of the authors' 18 topic do-files with StatsPAI (`sp.glm` and the count, ordered and
multinomial models) and checks them against the same do-files run in Stata 18.

## Scope

- Book's code: 18 Stata do-files in `original/`, one per topic (not per chapter), plus `rcal.c`
  (a C plug-in, out of scope). The do-files are the reference: each planned Stata do-file
  `stata/chNN.do` is the matching topic file with `parity_open`/`pex`/`psc` added after each
  estimation and the graphs removed.
- Data module: `glm4_data.py` (20 book data sets + Stata's `auto`, `cancer`, `oxygen`, `ships`).
- Planned scripts: 17 (one per topic do-file except `rcal.c`), about 210 estimation commands,
  of which about 150 are checkable against Stata; about 40 are simulations (🎲, or ✅ once the
  data are drawn in Python and read by Stata), about 30 need models StatsPAI lacks (⛔).
- Out of scope: graphs (`twoway`, `histogram`), density plots (`igauss.do` lines 1–28), the
  Monte Carlo loops' figures; `rcal.c`.

Chapter numbers: the do-files are by topic. The 4th edition's parts are I Foundations (Ch 1–5:
`glm.do`, `syn.do`), II Continuous (Ch 6–8: `gauss.do`, `gamma.do`, `igauss.do`), III Binomial
(Ch 9–11: `logit.do`, `nonlogit.do`, `overdis.do`), IV Counts (Ch 12–14: `poisson.do`,
`negbin.do`, `alternate.do`), V Multinomial (Ch 15–16: `ordered.do`, `unordered.do`), VI
Extensions (Ch 17–21: `quasi.do`, `cluster.do`, `bivariate.do`, `bayes.do`, plus the GOF
material in `gof.do`). **Check the numbers against the book's contents** and rename the
scripts accordingly; the mapping below uses these provisional numbers.

## Chapter plan

### ch04_glm_basics.py — Wald and LR tests, offsets (`glm.do`)

Data: `read("medpar")` (1,495).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex4_1 | Poisson GLM `los hmo white type2 type3` | glm.do:5 | `sp.glm("los ~ hmo + white + type2 + type3", data=d, family="poisson")` | `glm los hmo white type2 type3, family(poisson) link(log)` | ✅ |
| ex4_1_test | Wald test `white = -0.20` | glm.do:7 | `sp.test(ex4_1, "white = -0.20")` | `test white=-.20`, `psc ... r(chi2)` | ✅ |
| ex4_2_lr | constrained model by offset, LR test | glm.do:9–12 | `sp.glm(..., offset="offvar")`; LR = 2(ll_u − ll_c) as scalar | `glm ..., offset(offvar)`, `lrtest Unconstrained` | ✅ |

### ch05_data_synthesis.py — simulated GLMs (`syn.do`)

Every block draws data (`set seed`, `rnormal`, `rpoisson`, `rbinomial`, ...) and fits a GLM; some
run `simulate` loops (lines 151–157, 263–273, 306–323, 355, 373, 394, 412–424).
**Draw the data once in Python with a fixed seed, write CSV to the cache, read the CSV in the
do-file** (repo rule; Stata and NumPy RNGs differ). Then every fitted model is ✅ checkable.
Monte Carlo summaries of `simulate` loops (mean of 100–1000 replicated estimates) are 🎲 unless
the replicated data sets are also drawn in Python (expensive; prefer `PARITY_MC` / note).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex5_1 | xtgee on simulated AR errors, working correlation | syn.do:9–42 | `sp.gee(..., family="binomial", corstr="exchangeable")` | `xtgee y a b, family(binomial) link(logit)` | ✅ (data from Python) |
| ex5_2..ex5_8 | Gaussian/Poisson/binomial (logit, probit, cloglog) GLMs on synthetic data | syn.do:46–241 | `sp.glm(..., family=..., link=...)` | `glm yp x1 x2, ...` | ✅ |
| ex5_9_mc .. ex5_14_mc | `simulate` studies (coverage, AIC of NB vs Poisson, R²) | syn.do:244–430 | loop over `sp.glm` | `simulate ...` | 🎲 `PARITY_MC` |

### ch06_gaussian.py — Gaussian family (`gauss.do`)

Data: `lbw` (189), `beta` (315; the `beta.txt` table).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex6_1_ols | OLS `bwt lwt race2 race3 smoke ht ui` | gauss.do:6 | `sp.regress(...)` | `regress ...` | ✅ |
| ex6_1 | Gaussian GLM (ML, OIM) | gauss.do:8 | `sp.glm(..., family="gaussian")` | `glm ...` | ✅ |
| ex6_1_irls | same by IRLS (EIM SEs) | gauss.do:10 | `sp.glm(..., information="expected")` | `glm ..., irls` | ✅ |
| ex6_2 | `betap` on 9 covariates | gauss.do:15 | `sp.glm(...)` | `glm betap ...` | ✅ |
| ex6_3 | log link | gauss.do:29 | `sp.glm(..., link="log")` | `glm ..., link(log)` | ✅ |
| ex6_4 | lognormal: Gaussian GLM of `logbetap` | gauss.do:39 | `sp.glm(...)` | `glm logbetap ...` | ✅ |
| ex6_x_res | Pearson residual summaries | gauss.do:16,31,41 | from the result's residuals | `predict, pearson`; `summarize` | ✅ scalar (mean/sd) |

### ch07_gamma.py — gamma family (`gamma.do`)

Data: `claims` (frequency weights `number`), `cancer`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex7_1 | gamma GLM with `i.pa i.cg i.va [fw=number]`, IRLS | gamma.do:5 | `sp.glm("y ~ C(pa) + C(cg) + C(va)", family="gamma", weights="number", weights_as="frequency", information="expected")` | `glm y i.pa i.cg i.va [fw=number], family(gamma) irls` | ✅ |
| ex7_1_ml | same by ML | gamma.do:13 | `information="observed"` | `glm ... (no irls)` | ✅ |
| ex7_2 .. ex7_6 | `studytime age i.drug`: log/identity links, IRLS vs N-R, `scale(1)` | gamma.do:16–26 | `sp.glm(..., family="gamma", link=..., scale=1.0)` | as in file | ✅ |
| ex7_7 | exponential survival model | gamma.do:28 | `sp.survreg(..., dist="exponential")` (AFT) | `streg age i.drug, nohr distribution(exponential)` (PH metric!) | ✅ after sign flip — use `streg ..., time` in the reference instead |
| ex7_x_anscombe | Anscombe residuals | gamma.do:7 | **no StatsPAI Anscombe residual** — check `help` of the GLM result; else ⛔ | `predict, anscombe` | ⛔ unless available |

### ch08_inverse_gaussian.py (`igauss.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_1 | IG GLM on 25,000 simulated obs | igauss.do:21–30 | draw in Python (`rigaussian(mu, 4)` = numpy `wald(mu, 4)`), `sp.glm(..., family="inverse_gaussian")` | `glm xig x1 x2, family(igaussian)` on the CSV | ✅ |
| ex8_2 .. ex8_5 | `medpar1`: canonical, log, identity links, `i.codes` | igauss.do:33–37 | `sp.glm(..., family="inverse_gaussian", link=...)` | as in file | ✅ |

### ch09_binomial_logit.py (`logit.do`)

Data: `heart01` (5,388; `age2-age4` = `age2 age3 age4`), `warsaw` (25 grouped), `eec` (16 grouped).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex9_1 | logit GLM `death anterior hcabg kk2 kk3 kk4 age2 age3 age4` | logit.do:6 | `sp.glm(..., family="binomial")` | `glm ..., family(binomial)` | ✅ |
| ex9_1_irls | odds ratios, IRLS | logit.do:8 | `information="expected"`; compare coefficients (eform is display) | `glm ..., eform irls` | ✅ |
| ex9_2 | `logistic` + `estat classification` | logit.do:11–12 | `sp.logit(...)`, `sp.estat(r, "classification")` | as in file | ✅ (sensitivity, specificity, correct %) |
| ex9_3_hl | Hosmer–Lemeshow, 10 groups | logit.do:16 | `sp.logit_gof(r, groups=10)` | `estat gof, group(10) table` | ✅ χ² scalar (ties in grouping can differ: document) |
| ex9_4_atkinson | Atkinson's R for `anterior` | logit.do:29 | arithmetic on b, se, ll_0 | `display ...` | ✅ scalar |
| ex9_5 | `warsaw` linear model of the proportion | logit.do:66 | `sp.glm("proportion ~ age")` | `glm proportion age` | ✅ |
| ex9_6 | grouped logit `menarche age, family(binomial total)` | logit.do:71 | `sp.glm("cbind(menarche, total - menarche) ~ age", family="binomial")` (make `notmen = total - menarche` first) | as in file | ✅ |
| ex9_7, ex9_8 | `eec` grouped logit, with interaction | logit.do:112–114 | `cbind(yes, no) ~ ...`, `consnot:classwork` | as in file | ✅ |

### ch10_binomial_other_links.py (`nonlogit.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_1 | probit link, `heart01` | nonlogit.do:52 | `sp.glm(..., family="binomial", link="probit")` | as in file | ✅ |
| ex10_2 | grouped probit, `warsaw` | nonlogit.do:55 | as above with `cbind` | as in file | ✅ |
| ex10_3 | log-log link | nonlogit.do:73 | **no `link="loglog"` in `sp.glm`** (cloglog yes) | `link(loglog)` | ⛔ StatsPAI gap |
| ex10_4 | `warsaw` with logit, probit, loglog, cloglog | nonlogit.do:76–79 | three links ✅, loglog ⛔ | as in file | ✅/⛔ |
| ex10_5 | cloglog on paper damage data (input in the file) | nonlogit.do:135 | `sp.glm(..., link="cloglog")`, grouped | as in file | ✅ |
| ex10_6 | generalized binomial (`ml model d0 gbinreg_ll`) | nonlogit.do:140–164 | **no StatsPAI function** | as in file | ⛔ |
| ex10_7 | beta-binomial `betabin`, `titanic_altered` | nonlogit.do:174–175 | **no StatsPAI function**; `betabin` is user-written, not installed | `betabin ...` (needs install) | ⛔ |
| ex10_8 | zero-inflated beta-binomial `zibbin` | nonlogit.do:177–196 | none | `zibbin` (not installed) | ⛔ |

The data typed in with `input` inside the do-files (paper damage, `eec` cross-tab) must be
written to CSV once from Python (copy the numbers) so both sides read the same file.

### ch11_overdispersion.py (`overdis.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex11_1 | grouped logit on simulated `sim_data` | overdis.do:1–16 | draw in Python, `sp.glm(cbind(...))` | `glm y x1 x2 x3, family(binomial d)` | ✅ |
| ex11_2_mc | `GlogitSim` Monte Carlo | overdis.do:19–40 | loop | `simulate` | 🎲 |
| ex11_3 .. ex11_5 | omitted covariate, interaction | overdis.do:44–55 | `sp.glm` | as in file | ✅ |
| ex11_6 | `scale(x2)` with odds ratios | overdis.do:59 | `sp.glm(..., scale="x2", information="expected")` | `glm ..., irls scale(x2) eform` | ✅ |
| ex11_7 .. ex11_9 | grouped `heart01` (`die`/`cases`), x2 scale, log-log | overdis.do:61–73 | logit ✅; log-log ⛔ | as in file | ✅/⛔ |
| ex11_10 | Newey–West (`nwest(anderson 2)`) with log-log | overdis.do:79 | ⛔ (log-log, Anderson kernel) | as in file | ⛔ |
| ex11_11 | Williams' procedure `williams` | overdis.do:81 | none; `williams` is user-written, not installed | — | ⛔ |

### ch12_poisson.py (`poisson.do`)

Data: `medpar`, `doll` (exposure `pyears`), `cancer`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex12_1 | Poisson GLM, IRR | poisson.do:7 | `sp.glm(..., family="poisson")` | as in file | ✅ |
| ex12_2 | `irls scale(x2)` | poisson.do:9 | `scale="x2", information="expected"` | as in file | ✅ |
| ex12_3 | `cluster(provnum)` | poisson.do:11 | `cluster="provnum"` | as in file | ✅ |
| ex12_4, ex12_5 | `doll` with exposure, x2 scale; recoded `sa12 sa34 sa5` | poisson.do:15–23 | `exposure="pyears"` | as in file | ✅ |
| ex12_6_lm | LM test for overdispersion (`chival`) | poisson.do:27–38 | arithmetic on fitted μ | as in file (`chi2tail`) | ✅ scalars |
| ex12_7 | Poisson with exposure vs exponential `streg` | poisson.do:42–44 | `sp.glm(..., exposure="studytime")`; `sp.survreg(dist="exponential")` | as in file | ✅ (PH vs AFT: coefficients differ in sign; compare `streg, time` or negate) |
| ex12_8 | Wald tests with `accumulate` | poisson.do:48–49 | `sp.test(r, ["age = 0", "2.drug = -1.5"])` (name the factor term as StatsPAI does) | as in file | ✅ |
| ex12_9, ex12_10 | offset and constraints, LR tests | poisson.do:50–61 | offsets ✅; `constraints(1 2)` → **`sp.glm` has no constraints** — use an offset rewrite if exact, else ⛔ | as in file | ✅/⛔ |

### ch13_negative_binomial.py (`negbin.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex13_1 | `nbreg`, IRR | negbin.do:7 | `sp.nbreg(...)` | `nbreg ..., irr` | ✅ (α scalar) |
| ex13_2 | NB GLM with ML α | negbin.do:8 | `sp.glm(..., family="negative_binomial")` (estimates α) | `glm ..., family(nbinomial ml)` | ✅ |
| ex13_3 | NB GLM with **fixed** α = 0.09414 | negbin.do:13 | **no fixed-α NB family in `sp.glm`** (`alpha_nb` is only a start value) | `family(nbinomial 0.09414)` | ⛔ StatsPAI gap |
| ex13_4_mc | simulated NB, loop | negbin.do:16–35 | Python draws | as in file | ✅ / 🎲 |
| ex13_5 .. ex13_8 | canonical NB link `link(nbinomial)`, α = 1, x2 scale, cluster | negbin.do:62–68 | **no canonical NB link** | as in file | ⛔ |

### ch14_other_count_models.py (`alternate.do`, 518 lines)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex14_1 | Poisson vs zero-truncated Poisson on simulated data | alternate.do:21–33 | `sp.poisson`; zero-truncated: **no `tpoisson`** — check `sp.hurdle` internals; else ⛔ | `tpoisson yp x1 x2 if y>0` | ✅/⛔ |
| ex14_2 | ZIP with `inflate(x1 x2)` | alternate.do:37, 51 | `sp.zip_model("yp ~ x1 + x2", inflate=["x1","x2"])` | `zip ...` | ✅ |
| ex14_3 | `estat ic` on `rwm1984` models | alternate.do:53–58 | `r.aic`, `r.bic` | `estat ic` | ✅ |
| ex14_4 | ZIP and zero-inflated *marginalized* Poisson by `ml` | alternate.do:62–105 | ZIP ✅; marginalized ⛔ | as in file | ✅/⛔ |
| ex14_5 | Poisson–logit hurdle by `ml`, and the two parts separately | alternate.do:110–203 | `sp.hurdle(..., count_model="poisson")`; `sp.logit` + truncated part | as in file | ✅ |
| ex14_6 | NB-P (`NegbinpLL`), NB1, NB2, tests on `P` | alternate.do:208–287 | NB1/NB2: `sp.nbreg(dispersion="constant"/"mean")` ✅; NB-P ⛔ | as in file | ✅/⛔ |
| ex14_7 | `gnbreg` (heterogeneous α) | alternate.do:290–301 | **no gnbreg** | `gnbreg ..., lnalpha(...)` | ⛔ |
| ex14_8 | GLM NB with fixed α vs Poisson | alternate.do:295–297 | fixed α ⛔; Poisson ✅ | as in file | ✅/⛔ |
| ex14_9 | `azdrg112` Poisson, `estat ic` | alternate.do:314–323 | `sp.poisson` | as in file | ✅ |
| ex14_10 | censored Poisson / censored NB (`ml`, `cpoisson`-like) | alternate.do:327–393 | **none** | as in file (or built-in `cpoisson`) | ⛔ |
| ex14_11 | finite mixtures `fmm 3: poisson`, `fmm 3: nbreg` | alternate.do:396–432 | Poisson: `sp.fmm("los ~ male + emergency + age75", data=d, k=3, family="poisson")`; NB mixtures: **`sp.fmm` has only gaussian/logit/poisson** | `fmm 3: poisson ...` | ✅ Poisson (several local maxima: compare ll first); ⛔ NB |
| ex14_12 | `nbregp`, `nbregf`, `nbregw` (Hilbe's NB-P, famoye, waring) | alternate.do:435–510 | none | user-written, not installed | ⛔ |
| ex14_13 | heaping model (`GetHeapPred`) | alternate.do:439–504 | none | as in file | ⛔ |

### ch15_ordered.py (`ordered.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex15_1 .. ex15_3 | ologit, oprobit, gologit2 on simulated `ys` | ordered.do:5–31 | `sp.ologit`, `sp.oprobit`, `sp.gologit` | as in file | ✅ (data from Python) |
| ex15_4 .. ex15_9 | `auto`: `rep78 foreign length displacement` with ologit/oprobit/gologit2 links logit/probit/cloglog/loglog | ordered.do:41–68 | `sp.ologit`, `sp.oprobit`, `sp.gologit(link="logit"|"probit")` | as in file | ✅ logit/probit; ⛔ cloglog/loglog (`sp.gologit` has only logit and probit) |
| ex15_10 | Brant test | ordered.do:79–81 | check `sp.estat`/`sp.gologit` for a Brant test; else ⛔ | `brant, detail` (spost13, installed) | ✅/⛔ |
| ex15_11 | `gologit2 ..., autofit lrforce`, `npl(foreign)` | ordered.do:83–87 | `sp.gologit(pl=..., npl=["foreign"])`; autofit ⛔ | as in file | ✅/⛔ |
| ex15_12 | `edreligion` ologit/gologit2/mlogit with constraints | ordered.do:89–112 | ologit ✅, constrained mlogit ⛔ | as in file | ✅/⛔ |

### ch16_unordered.py (`unordered.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex16_1 | mlogit `death ...` on `heart` vs binomial GLM | unordered.do:5–11 | `sp.mlogit`, `sp.glm` | as in file | ✅ |
| ex16_2 | `tbl19-2` mlogit, base 4, subsets (IIA) | unordered.do:13–37 | `sp.mlogit(..., base=4)` | as in file | ✅ |
| ex16_3 | `medpar` `admit white (los)`, rrr, base(2), `estat ic`, LR vs ologit | unordered.do:41–73 | `sp.mlogit`, `sp.ologit` | as in file | ✅ |
| ex16_4 | `mprobit`, incl. `probitparam` | unordered.do:75–117 | `sp.mprobit(...)` (lazy-loaded; check `probitparam` equivalent `scale`) | as in file | ✅ (simulated integrals: check exactness) |

### ch17_quasi_likelihood.py (`quasi.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex17_1 | `accident` logit with `vce(robust)` | quasi.do:5 | `sp.glm(..., robust="robust")` | as in file | ✅ |
| ex17_2 | `scale(x2)` | quasi.do:7 | `scale="x2"` | as in file | ✅ |
| ex17_3 | user family `binsq` (variance μ²(1−μ)²) | quasi.do:27–150 | **no user-defined variance function** | as in file | ⛔ |
| ex17_4 | Tweedie families `tweedie 1`/`tweedie 0` vs Poisson/Gaussian | quasi.do:227–231 | Poisson/Gaussian ✅; **no Tweedie** | `family(tweedie ...)` is user-written via glm? check in Stata | ✅/⛔ |

### ch18_clustered.py (`cluster.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex18_1 | `ships`: Poisson GLM, cluster SE, exposure | cluster.do:5–6 | `sp.glm(..., exposure="service", cluster="ship")` | as in file | ✅ |
| ex18_2 | ship dummies | cluster.do:8 | `+ C(ship)` | as in file | ✅ |
| ex18_3 | `xtpoisson, fe` | cluster.do:11 | `sp.fepois("accident ~ ... | ship", offset=log(service))` — same slopes and SEs as conditional FE Poisson | as in file | ✅ (check SE equality) |
| ex18_4 | `xtpoisson, re normal` | cluster.do:13 | `sp.multilevel.mepoisson(..., group="ship", offset=...)` | `xtpoisson ..., re normal` (or `mepoisson`) | ✅ (quadrature: match points) |
| ex18_5 | `xtpoisson, re` (gamma) | cluster.do:15 | **no gamma-RE Poisson** | as in file | ⛔ |
| ex18_6 | `gllamm` | cluster.do:18 | as ex18_4 | gllamm not installed; drop | — |
| ex18_7 | GEE `xtpoisson, pa vce(robust)` | cluster.do:43 | `sp.gee(..., family="poisson", corstr="exchangeable")` | as in file | ✅ |
| ex18_8 | multinomial with random effect via `gsem` | cluster.do:21–40 | none | `gsem` | ⛔ |
| ex18_9 | simulated GLMs | cluster.do:46–64 | Python draws | as in file | ✅ |

### ch19_bivariate.py (`bivariate.do`)

All five models (bivariate Poisson, bivariate binomial, Famoye bivariate Poisson, Marshall–Olkin
bivariate NB, Famoye bivariate NB) are custom `ml` evaluators on simulated data: ⛔ (no StatsPAI
functions). Port only the univariate starting fits (`poisson y1 x11 x12`, `nbreg ...`) as ✅
with data drawn in Python. File: bivariate.do:75–369.

### ch20_bayesian_glm.py (`bayes.do`, 625 lines)

30 `bayesmh` runs on the book's data. StatsPAI's `sp.bayes_regress(model="normal"|"logit"|
"poisson"|"negbin"|"probit")` and `sp.bayes_mixed` fit several of the same models. MCMC
estimates are random on both sides: compare posterior means with a tolerance of
3·√(MCSE_py² + MCSE_stata²) (`bayesstats summary` gives Stata's MCSE). `tools/compare.py`'s
`PARITY_MC` is built for proportions, not posterior means: either extend it (ask the user first)
or report these as 🎲 with notes. Models with priors StatsPAI cannot express (custom `llf()`
evaluators) are ⛔. Read `bayes.do` block by block; the priors (`prior({y:}, normal(0,1000))`
etc.) must be matched exactly.

### ch21_goodness_of_fit.py (`gof.do`)

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex21_1 .. ex21_6 | marginal effects after binomial/Poisson GLMs: `dydx(*) atmeans`, AME, factor `i.kids` | gof.do:6–30 | `sp.margins(r, method="ame")` / `at="mean"` (check how `sp.margins` asks for MEM and discrete changes) | as in file | ✅ |

## Book-specific pitfalls

- **IRLS vs ML.** `glm ..., irls` gives expected-information SEs (`information="expected"`);
  plain `glm` uses Newton–Raphson with OIM. For canonical links the two coincide; for gamma
  log/identity, IG and probit they do not.
- **`scale(x2)` / `scale(dev)` / `scale(1)`**: `sp.glm(scale=...)`. Check that StatsPAI's x2
  scale uses N−k as Stata does.
- **`age2-age4`** is a varlist range: write `age2 + age3 + age4`.
- **Factor variables** `i.pa i.cg i.va`, `i.drug`, `i.codes`: base = lowest level; keep the
  term order of the Stata command.
- **Grouped binomial** `family(binomial total)`: `sp.glm` takes `cbind(successes, failures)`;
  its log likelihood omits the binomial coefficients (documented) — compare coefficients, SEs
  and deviance, not ll.
- **Exponential/Weibull `streg`** defaults to the PH metric; `sp.survreg` is AFT.
- **Simulated data**: every `set seed` block must be replaced by Python draws saved as CSV
  (`glm4_data` cache), never by Stata draws (CI has no Stata).
- **Stata's own data** (`auto`, `cancer`, `ships`, `oxygen`) are read from the r18 copies in
  `glm4_data.py`; `sysuse cancer` in the do-files should become `use` of the same file.
- **User-written Stata commands** not installed: `betabin`, `zibbin`, `williams`, `nbregp`,
  `nbregf`, `nbregw`, `gllamm`. Installed: `gologit2`, `brant`. Drop or mark ⛔ the others
  rather than installing unknown packages.

## StatsPAI gaps found while planning

- `sp.glm`: no log-log link; no canonical negative binomial link; no fixed-α
  `family(nbinomial k)`; no Tweedie family; no user-defined variance (quasi) families; no
  linear constraints; Anscombe residuals (check).
- No zero-truncated Poisson/NB (`tpoisson`, `tnbreg`) as stand-alone commands.
- No generalized NB (`gnbreg`), NB-P, Famoye/Waring NB, censored Poisson/NB (`cpoisson`).
- No beta-binomial or zero-inflated beta-binomial.
- No gamma random-effects Poisson (`xtpoisson, re`).
- No bivariate count models (bivariate Poisson/NB).
- `sp.gologit`: only logit and probit links; no `autofit`; Brant test (check `sp.estat`).
- `sp.fmm`: only gaussian, logit and poisson classes (no negative binomial or gamma mixtures).

## Suggested order

1. `ch06`–`ch09`, `ch12`, `ch21` (S each): plain `sp.glm` on the book's data, nearly all ✅.
2. `ch04`, `ch10`, `ch11`, `ch13`, `ch15`, `ch16`, `ch17`, `ch18` (M): mixed ✅/⛔.
3. `ch05`, `ch19` (M): need the simulated data drawn in Python first.
4. `ch14` (L): long file, many custom `ml` models.
5. `ch20` (L): Bayesian runs; decide the MCMC comparison rule with the user first.

Overall effort: L (many examples), but most are routine `glm` calls.
