# Porting plan: Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed., 2013)

Status: **done (2026-12-08).** All twelve chapter scripts (`ch01`, `ch03`–`ch13`) and their
do-files are written and compared; see [`parity/PARITY.md`](parity/PARITY.md), the book's
[`README.md`](README.md) and the StatsPAI report
[`StatsPAI问题汇总-cameron-trivedi-count-data-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-cameron-trivedi-count-data-done.md).
The plan below is kept as a record; where the scripts differ from it (for example `sp.fepois`
for `xtpoisson, fe vce(robust)` gives ⚠️, the Chapter 12 chain is compared on shared random
numbers, `rcal`/`qvf`/`cme`/`mtreatreg` stay not covered) the scripts' headers say why.

## Scope

- Book's code: `original/racd01.do` … `racd13.do` (Chapter 6 in five parts `racd06p0`–`p4`,
  Chapter 11 also `racd11p2`), R programs for Chapters 3–7 and 9–11. **The do-files are the
  Stata reference**: copy each block into `stata/chNN.do` (data path through `racd_setup.do`,
  as in the drafted chapters) and add `pex`/`psc`.
- Data module: `racd_data.py` (12 data sets). Chapters 12 and 13 simulate their data: draw in
  Python with a fixed seed, save CSV, let Stata read it.
- Remaining scripts: 8 (`ch06`–`ch13`), about 150 estimations, about 85 ✅, about 15 🎲,
  about 50 ⛔ (finite mixtures of negative binomials, NB1 truncated models, `ml` programs,
  user-written commands that are not installed or have no StatsPAI counterpart).
- Out of scope: graphs, the R nonparametric/semiparametric programs of Chapter 11, and
  `racd06p0.do` (data preparation only).

## Stata 18 versus the authors' commands

- `fmm …, components(k) mixtureof(poisson|negbin1|negbin2)` is the old user-written `fmm`
  (Deb), not installed. Rewrite as Stata 18 `fmm k: poisson …` / `fmm k: nbreg …,
  dispersion(constant|mean)`; `constraints(1/i)` become `fmm k, … : nbreg …` with
  `constraint` lines on the class-specific coefficients. Starting values and labels differ: check
  that the log likelihood matches the book's before exporting.
- `ztnb`/`ztp` (old) → `tnbreg …, ll(0) dispersion(mean|constant)` / `tpoisson …, ll(0)`.
- `hnblogit` and `countfit` are installed (user-written, in `~/Library/Application
  Support/Stata/ado/plus`); `hplogit` is **not** installed — fit the Poisson hurdle by hand
  (logit on `y>0` plus `tpoisson … if y>0, ll(0)`), which has the same separable likelihood.
- `zip …, vuong` / `zinb …, vuong`: Stata 18 no longer documents the `vuong` option. Compute
  the Vuong statistic in the do-file from the per-observation log likelihoods (`predict …, pr(0)`
  etc.) and compare with `sp.vuong(m1, m2)`.
- `mtreatreg`, `rcal`, `simex`, `qvf`, `gllamm`, `cme`: not installed. Do not install without
  asking the user; their examples are ⛔ for now.

## Chapter plan

### ch06_empirical_illustrations.py (racd06p1–p4; Chapter 6)

Data: `racd06data1healthcare` (OFP, Deb–Trivedi), `racd06data2rectrips` (TRIPS),
`racd06data3fertilityswiss` (children), `racd06data4fertilitybritish`, `simresults`.

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| OFP Poisson, NB1, NB2 robust | racd06p1.do:99–109 | `sp.poisson(..., robust="robust")`, `sp.nbreg(..., dispersion="constant"|"mean", robust="robust")` | ✅ |
| logit of `OFP>0` | racd06p1.do:119 | `sp.logit` | ✅ |
| NB1/NB2 binary models via `ml lfNB1binary/lfNB2binary` | racd06p1.do:136, 153; racd06p2.do:332–336 | none (no generic ML) | ⛔ |
| `ztnb … if OFP>0` NB1 / NB2 | racd06p1.do:162, 168; racd06p2.do:366 | NB2: the count part of `sp.hurdle(..., count_model="negbin")` is the zero-truncated NB2 on `y>0` (separable likelihood); NB1: none | NB2 ✅ (check that the hurdle's count part is NB2 and reports α), NB1 ⛔ |
| `fmm` 2/3 components NB1/NB2, with and without constraints; `estat ic` | racd06p1.do:202–283, 354–517; racd06p2.do:284–300; racd06p3.do:129 | `sp.fmm` has no NB components | ⛔ |
| `fmm` 2/3 components Poisson | racd06p2.do:273–277; racd06p3.do:106–136 | `sp.fmm(formula, d, k=2, family="poisson")` | ✅ (label switching: sort components by mean before exporting) |
| `hnblogit`, `hplogit` hurdles | racd06p1.do:341; racd06p3.do:141–145 | `sp.hurdle(..., count_model="negbin"|"poisson")` (binary part is logit) | ✅ |
| TRIPS Poisson / `glm` robust; overdispersion test regressions (`ystar ~ muhat`) | racd06p2.do:114–144 | `sp.poisson`, `sp.glm(family="poisson", robust="hc0")`, `sp.regress` | ✅ |
| goodness-of-fit regression on cell indicators | racd06p2.do:148–206 | `sp.regress` on the constructed variables | ✅ |
| TRIPS NB2/NB1 + `estat ic` | racd06p2.do:211–244 | `sp.nbreg`, `sp.estat(r, "ic")` | ✅ |
| `zip`, `zinb` with `inflate()`; Vuong | racd06p2.do:386–401; racd06p3.do:150–186 | `sp.zip_model(..., inflate=[...])`, `sp.zinb`, `sp.vuong` | ✅ |
| intercept-only fertility models | racd06p3.do:53–101 | `sp.poisson("children ~ 1")`, `sp.nbreg` | ✅ |
| Simulations: Poisson vs mixture, hurdle `ml lfpoissonbinary`, `ztp`; LR test distribution | racd06p4.do:98–202 | draw in Python; `sp.poisson`, `sp.fmm(family="poisson")`; hurdle `ml` ⛔; `ztp` ↔ `sp.hurdle` count part | ✅ on the drawn data; distribution of the LR statistic 🎲 (or compare the stored `simresults`) |

### ch07_time_series.py (racd07; Chapter 7)

Data: `racd07data1strikes` (108 months), `racd07data2stocktrades`.

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| `glm STRIKES OUTPUT, family(poisson) vce(robust)` | racd07.do:79 | `sp.glm(..., family="poisson", robust="hc0")` | ✅ |
| `vce(hac nwest 4/8/12/16)` | racd07.do:81–87 | `sp.glm(..., robust="hac")` takes **no lag argument**: it always uses ⌊4(n/100)^(2/9)⌋ = 4 lags at n = 108 | `nwest 4` ✅ (coincides); 8/12/16 ⛔ — gap |
| trend models `MONTH`, intercept only | racd07.do:110–114 | `sp.glm` | ✅ |
| `corrgram STRIKES / RESIDUAL / PEARSON, lags(12)` (Table 7.3) | racd07.do:135–141, 297–313 | `sp.corrgram(series, lags=12)` | ✅ (AC, PAC, Q; residuals from the fitted Poisson) |
| AR regressions of Pearson residuals | racd07.do:173–179 | `sp.regress` with lags built in pandas | ✅ |
| `countfit` | racd07.do:199–201 | none (the predicted-probability table can be computed from `sp.poisson` / `sp.nbreg`) | ⛔ (or ✅ by hand: mean predicted Pr(y = k), k = 0…10) |
| lagged-dependent Poisson (`L.lnystar`, `L2.`, `L3.`, `lnytwostar`, `dy0`) | racd07.do:218–246 | `sp.poisson(..., robust="robust")` with lags in pandas | ✅ |
| `nl` autoregressive count models | racd07.do (later blocks) | `sp.nls("y ~ ...", d, start=...)` | ✅ |
| stock-trades models | racd07.do (later blocks) | Poisson/NB on the lagged counts | ✅ where they are `poisson`/`nbreg`; `ml` ⛔ |

### ch08_multivariate.py (racd08; Chapter 8)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| separate NB2, NB1, Poisson for each count | racd08.do:206–245, 344–350 | `sp.nbreg`, `sp.poisson` | ✅ |
| orthogonal-polynomial dependence tests (`regress one Q1y1Q1y2, noconstant`) | racd08.do:254–263 | `sp.regress("one ~ 0 + q", d)`; n·R² | ✅ |
| bivariate NB via `ml lfnbbivariate` (EMR, HOSP) | racd08.do:329 | none | ⛔ — gap |

### ch09_panel.py (racd09; Chapter 9)

Data: `racd09data` (patents, 346 firms × 5 years).

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| `xtsum` | racd09.do:73 | `sp.xtsum(d, vars, id="id")` | ✅ |
| pooled Poisson / NB2, default, robust, `vce(cluster id)`; Poisson with `i.id` | racd09.do:110–150 | `sp.poisson(..., cluster="id")`, `sp.nbreg`; `sp.fepois("PAT ~ x | id", d)` | ✅ |
| `xtgee` Poisson exchangeable / AR(1), robust | racd09.do:159–167 | `sp.gee(f, d, id="id", family="poisson", corstr="exchangeable"|"ar1", time="YEAR")` | ✅ (AR(1) needs equally spaced `time`) |
| `xtgee` NB with fixed α = 0.7785956 | racd09.do:177–183 | `sp.gee(family="negative_binomial")` holds α at **1** | ⛔ — gap (no fixed-α NB variance) |
| `xtpoisson, fe` (+ `vce(robust)`) | racd09.do:191–194 | `sp.fepois("PAT ~ x | id", d, vcov="iid"|{"CRV1": "id"})` — the conditional and dummy-variable Poisson give the same β and default SE | ✅ (robust: Stata clusters on the panel; check the small-sample factor) |
| `xtnbreg, fe` / `re` | racd09.do:207, 471 | `sp.xtnbreg(..., entity="id", model="fe"|"re")` | ✅ |
| `xtpoisson, re` (gamma) and CRE with `$MEANS` | racd09.do:283, 493 | none (no gamma random effects) | ⛔ — gap |
| `xtpoisson, re normal` | racd09.do:292 | `sp.multilevel.mepoisson(d, "PAT", x, group="id", nAGQ=12)` | ✅ (Stata: `intpoints(12)` adaptive; match quadrature) |
| `vce(boot, reps(400) seed(10101))` | racd09.do:286, 474, 496, 526, 545 | point estimates as above; bootstrap SEs | 🎲 (SEs within Monte Carlo error, or leave out) |
| `xtpoisson …, pa vce(robust)` | racd09.do:520, 541 | `sp.gee(family="poisson", corstr="exchangeable")` | ✅ |
| dynamic models (`$XLISTD`, `$XLISTD2`), cluster | racd09.do:513–545 | `sp.poisson(..., cluster="id")` | ✅ |
| GMM with predetermined regressors (`gmm gmm_poipre`, `gmm_poi2`), `estat overid` | racd09.do:581–616 | `sp.gmm(moment_fn, theta0, ...)` with the quasi-differenced moments written in Python | ✅ (moment function must match the evaluator; one-step vs two-step weight) |

### ch10_endogeneity.py (racd10; Chapter 10)

Data: `racd10data` (docvis, private, medicaid; instruments income, ssiratio).

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| Poisson / NB2 ignoring endogeneity | racd10.do:65–69 | `sp.poisson`, `sp.nbreg` | ✅ |
| first stage; control-function Poisson / NB2 with `pres` | racd10.do:75–88, 183–191 | `sp.regress`, then `sp.poisson`/`sp.nbreg` with the residual | ✅ (point estimates and the conventional SEs) |
| `bootstrap _b, reps(400) seed(10101): poisson2step` / `NB2step` / `poisson2step2` | racd10.do:107, 126, 210 | Python bootstrap of the two steps (`sp.bootstrap`) | 🎲 |
| GMM additive / multiplicative IV, `estat overid` | racd10.do:132–151, 216–221 | `sp.ivpoisson(d, y="docvis", x=..., endog="private", instruments=["income","ssiratio"], errors="additive"|"multiplicative", method="twostep")`; or `sp.gmm` with the same moments | ✅ (check the weight matrix step; Hansen J) |
| probit selection model | racd10.do:171 | `sp.probit` | ✅ |
| `mtreatreg` (multinomial treatment) | racd10.do:234–239 | none; not installed in Stata | ⛔ |

### ch11_flexible.py (racd11, racd11p2; Chapter 11)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| Poisson, NB2 (and intercept-only NB2) | racd11.do:82–109 | `sp.poisson`, `sp.nbreg` | ✅ |
| NB2-P1 (`ml lfnb2p1`), Poisson polynomial `lfpp1/2/3` with `estat ic` | racd11.do:181–304 | none | ⛔ — gap (no generic ML / series-expansion count models) |
| 2-component NB2 `fmm` | racd11.do:233 | none | ⛔ |
| R semiparametric programs | `racd11.R` | — | out of scope |

### ch12_computation.py (racd12; Chapter 12)

Poisson on simulated data and a Metropolis–Hastings chain written in Mata (racd12.do:52–204).
Draw the data and run the chain in Python (or with `sp.bayes_regress(model="poisson", ...)`),
save the chain to CSV, and compare **on the same chain**: `summarize b`, `corrgram b,
lags(20)` ↔ `sp.corrgram`, `newey b, lag(40)` ↔ `sp.regress("b ~ 1", d, hac_lags=40)` (Monte Carlo
standard error of the chain mean). Point estimate `poisson y x` ✅. Comparing two different
samplers is 🎲. Effort S.

### ch13_measurement_error.py (racd13; Chapter 13)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| simulated data (x1 measured with error, instrument z) | racd13.do | draw in Python → CSV | — |
| `regress` / `poisson` / `nbreg` on true vs mismeasured x | racd13.do:95–104, 231–240, 338–360 | `sp.regress`, `sp.poisson`, `sp.nbreg` | ✅ |
| `gmm (y - exp(...)), instruments(z x2) onestep` | racd13.do:141, 275, 353 | `sp.gmm` or `sp.ivpoisson(..., errors="additive", method="onestep")` | ✅ |
| `rcal`, `simex`, `qvf`, `gllamm` | racd13.do:109–370 | `sp.simex(..., family="poisson")` exists (lazy-loaded) but the Stata `simex` is not installed | ⛔ until the user agrees to install the Stata Journal packages; then `simex` Poisson could be ✅ (NB `simex` ⛔: `sp.simex` has no NB family) |

## Book-specific pitfalls

- **Term names.** Follow the drafted chapters: Stata's `/lnalpha` is exported as `/_lnalpha` by
  `pnz`; `racdfit.nbfull` gives StatsPAI the same names.
- **Upper-case variable names** (`OFP`, `TRIPS`, `PAT`) are as in the data; keep them.
- **Global macros.** `$XLIST` differs by do-file and sometimes inside one (`$XLISTSHORT`,
  `$XLISTD2`); copy the definition next to each block.
- **Constraints in `fmm`** are specified by the old syntax as numbered constraints on
  component equations; they will not port line by line to Stata 18 `fmm` — skip if NB.
- **Bootstrap SEs** use 400 replications with seed 10101 in Stata; Python cannot reproduce
  Stata's resampling, so they are 🎲 at best.

## StatsPAI gaps found while planning

- No finite mixtures of negative binomials (`sp.fmm` families: gaussian, logit, poisson).
- No zero-truncated NB1 (`tnbreg, dispersion(constant)`); NB2 only through `sp.hurdle`.
- `sp.glm(robust="hac")` has no lag argument (fixed at ⌊4(n/100)^(2/9)⌋).
- `sp.gee(family="negative_binomial")` fixes α at 1; Stata's `family(nbinomial #)` sets it.
- No gamma random-effects Poisson (`xtpoisson, re`).
- No generic ML (`ml model lf`) for user likelihoods (NB binary, bivariate NB, NB-P, Poisson
  polynomial).
- No bivariate count models.
- No multinomial treatment-effects model (`mtreatreg`).
- No regression calibration / quasi-likelihood ME (`rcal`, `qvf`); `sp.simex` lacks NB.

## Suggested order

1. `ch09_panel.py` (M) and `ch10_endogeneity.py` (M): mostly ✅.
2. `ch07_time_series.py` (M), `ch08_multivariate.py` (S).
3. `ch06_empirical_illustrations.py` (L: many `fmm` rewrites, half ⛔).
4. `ch12_computation.py` (S), `ch13_measurement_error.py` (S), `ch11_flexible.py` (S).

Overall effort: L for the rest of the book.
