# Porting plan: Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2013)

Status: done (2026-12-08). Chapters 2, 3 + 12, 5, 6, 7, 8, 9 and 10 are ported (168 results: 151 ✅ · 6 ⚠️ · 11 ❌; see [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md)). Deviations from this plan: the scripts are named `ch03_costs.py`, `ch07_retirement.py`, `ch08_health_wages.py`, `ch09_panel_probit.py`; the Chapter 3/12 cross-validation has 100 folds (the book's code), not 10; the random-effects probits of Chapters 9 and 10 (`xtprobit`) are not covered (`sp.panel_probit` ran over an hour on one fit and takes no formula for `margins, predict(pu0)`); the sqrt-link gamma GLM does not converge in `sp.glm`. The plan below is kept as written.

**Decision (2026-12-08):** Chapters 4 (SHARE) and 11 (ECHP) are out of scope: their data are released only to registered users.

## Scope

- Book's code: `original/AHE_2ed_Ch_2.do` … `AHE_2ed_Ch_11.do` (Chapters 3 and 12 share one
  file, `AHE_2ed_Ch_3&12.do`) and helpers: `APE_probit.do`, `APE_mvprobit.do`,
  `hausman_alt.do`, and the `ml` evaluators `gop do file.do`, `hopit do file.do`,
  `lcnb_pan do file.do`, `lchurdle_pan do file.do`. **The book's do-files are the Stata
  reference**: copy each block into `stata/chNN.do`, change the `use` path, add `pex`/`psc`.
  File names with spaces and `&` must be quoted in Stata (`do "AHE_2ed_Ch_3&12.do"`) and in the
  shell.
- Data module: `ahe_data.py` — `ch2`, `ch3`, `ch5`, `ch6`, `ch7`, `ch8` (BHPS and HALS extracts).
  **Chapters 4 (SHARE vignettes, `AHE_2ed_Ch_4a.dta`) and 11 (ECHP, `AHE_2ed_Ch_11.dta`) have no
  published data** (licensed surveys): those chapters are ⛔ unless the user supplies the files.
- Planned scripts: 8 (Chapters 2, 3 + 12, 5, 6, 7, 8, 9, 10), about 150 estimations, about
  110 ✅, about 5 🎲 (IPW and split-sample loops are deterministic; only bootstrap would be MC),
  about 35 ⛔ (mvprobit, gamma mixtures, Gompertz, user `ml` evaluators, Chapters 4 and 11).
- Out of scope: graphs (`sts graph`, `kdensity` plots), and Chapters 4 and 11 without data.

## Chapter plan

Line numbers are those of the original do-files.

### ch02_health_dynamics_ordered.py (AHE_2ed_Ch_2.do; data `ch2`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| descriptive tables of `hlstat` by wave | :37–55 | pandas, `sp.tab` | ✅ |
| `oprobit hlstat $xvarsm, cluster(pid)` | :56 | `sp.oprobit(f, d, cluster="pid")` | ✅ (cut points named `/cut1`…: map to StatsPAI's threshold names) |
| `hopit` / `gop` helper programs | `hopit do file.do`, `gop do file.do` | none (user `ml` evaluators) | ⛔ |

### ch03_ch12_costs.py (AHE_2ed_Ch_3&12.do; data `ch3`)

Every model is fitted on the full sample (robust SEs) and in a 10-fold split-sample loop over
`idq`, followed by the Pregibon link test (`test xbhat2`), the Pearson correlation test and the
Copas test (`regress y yfv` / `test yfv==1`). The loops are deterministic once `idq` is fixed:
**read `idq` from the data** (or reproduce its construction exactly), do not draw it again.

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| OLS on `totexp`, link tests, RESET-style checks | :61–127 | `sp.regress`, `sp.test`, `sp.estat(r, "ovtest")` | ✅ |
| OLS on `y`, robust, split-sample + Copas | :153–179 | `sp.regress(..., robust="hc1")` in a pandas loop | ✅ |
| log OLS with smearing retransformation | :192–227 | `sp.regress("lny ~ ...")`, Duan smearing by hand | ✅ |
| square-root OLS | :237–271 | `sp.regress` | ✅ |
| Poisson (QML) robust | :323–348 | `sp.poisson(..., robust="robust")` | ✅ |
| generalized gamma `gengam2 $xvars, vce(robust) time` (user-written, not installed; Stata 18: `streg …, d(ggamma) time`), link test, `hoslem` | :350–430 | `sp.survival.survreg` has no generalized gamma | ⛔ — gap |
| `glm` gamma with power 0.5 link; gamma log; gaussian log; poisson log (all robust) | :443–583 | `sp.glm(f, d, family="gamma", link="sqrt")` (the string `"power"` alone means power 1; `"sqrt"` is power 0.5), `link="log"`, `family="gaussian", link="log"`, `family="poisson"` with `robust="hc0"` | ✅ (Stata `glm, vce(robust)` has no n/(n−k) factor: use `hc0`, confirm with one model first) |
| `fmm … components(2) mixtureof(gamma)` + split-sample | :632–653 | `sp.fmm` has no gamma components; Stata 18: `fmm 2: glm y $xvars, family(gamma) link(log)` | ⛔ — gap |

### ch05_health_lifestyles.py (AHE_2ed_Ch_5.do, APE_probit.do; data `ch5`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| probit `death` on SAH, smoking, drinking, with/without instruments; RESET-type test with `yhat2` | :171–187 | `sp.probit`, `sp.test(r, "yhat2 = 0")` | ✅ |
| `mvprobit` 4 equations (SML, Halton draws) | :194–202 | none; `mvprobit` not installed | ⛔ — gap (`sp.biprobit` only does two equations) |
| single-equation probits for each outcome; APEs | :225–243, APE_probit.do | `sp.probit`, `sp.margins(r, d)` | ✅ |

### ch06_smoking_duration.py (AHE_2ed_Ch_6.do; data `ch6`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| `stset starting, failure(start)`; Kaplan–Meier, Nelson–Aalen | :108–115 | `sp.kaplan_meier(...)` | ✅ (export S(t) at chosen t; the graphs are out of scope) |
| `streg $xstart, d(exp) time`, `d(w) time`, `d(lognormal)`, `d(loglogistic)` — age of starting | :127–255 | `sp.survival.survreg(f, d, duration=..., event=..., dist="exponential"|"weibull"|"lognormal"|"loglogistic")` (AFT) | ✅ (Weibull/exponential: Stata `time` is AFT, matching `survreg`; check ancillary `ln_p` vs StatsPAI's scale) |
| same four for quitting (`$xquit`), Weibull AFT | :290–343 | as above | ✅ |
| mortality (`$xls`): exp, Weibull, lognormal, loglogistic | :382–415 | as above | ✅ |
| `d(gompertz)` (PH metric), `nohr`/`hr`; `estimates stats` | :426–449 | `survreg` has no Gompertz | ⛔ — gap (the AIC/BIC table compares the other four only) |

### ch07_retirement_hazard.py (AHE_2ed_Ch_7.do; data `ch7`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| `oprobit hlstatc4` on health problems (health index) | :67 | `sp.oprobit` | ✅ |
| `stset time, id(pid) failure(retired==1) origin(risk50) enter(age0)`; KM by `hlltyes0` | :103–114 | `sp.kaplan_meier(d, duration=..., event=..., group="hlltyes0", start=...)` (`start` gives delayed entry) | ✅ |
| discrete-time `cloglog` with age dummies, `eform`; `estat ic` | :139–140, :157–158 | `sp.cloglog`, `sp.estat(r, "ic")` | ✅ |
| `glm _d …, f(bin) l(cloglog)` | :141 | `sp.glm(family="binomial", link="cloglog")` | ✅ |
| `xtcloglog …, re` | :142–162 | none (no RE cloglog) | ⛔ — gap |

### ch08_health_wages_panel.py (AHE_2ed_Ch_8.do, hausman_alt.do; data `ch8`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| pooled OLS | :51 | `sp.regress` | ✅ |
| `xtreg re`, `xtreg fe`, `hausman fixeff raneff` | :57–65 | `sp.panel(d, f, entity="pid", time="wavenum", method="re"|"fe")`, `sp.hausman(fe, re)` | ✅ |
| Hausman–Taylor and Amemiya–MaCurdy `xthtaylor …, endog(...)` (+ `amacurdy`), Hausman tests vs FE | :77–88 | `sp.xthtaylor(f, d, id="pid", endog=[...], method="ht"|"amacurdy", time="wavenum")` | ✅ |
| `hausman_alt.do` (robust Hausman via auxiliary regression) | hausman_alt.do | `sp.regress` with cluster | ✅ |

### ch09_dynamic_panel_probit.py (AHE_2ed_Ch_9.do; data `ch2`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| pooled probits with `robust cluster(pid)`, balanced (`allwavesm==1`) and unbalanced; Mundlak means (`$xvarm`); lagged health and initial conditions (`$xvard`, `$xvarw`) | :115–243 | `sp.probit(f, d, cluster="pid")` | ✅ |
| `margins, dydx(*)` after the pooled probits | :117–240 | `sp.margins(r, d)` | ✅ (factor-variable versions `$xvars_f`: dummies must be declared as factors for discrete changes) |
| `xtprobit …, intp(24)` RE probits; `margins, dydx(*) predict(pu0)` | :146–255 | `sp.panel_probit(d, y, x, id="pid", time="wavenum", method="re", n_quadrature=24)`; margins at u = 0 via `sp.margins(..., predict=...)` (check) | ✅ (Stata uses adaptive quadrature by default for `xtprobit`; match with `intmethod(ghermite)` or check `sp.panel_probit`'s rule) |
| Wooldridge initial-conditions model | :228–255 | as above with initial values and means | ✅ |
| `gllamm` (Heckman initial conditions) | later blocks | none; not installed | ⛔ |

### ch10_attrition.py (AHE_2ed_Ch_10.do; data `ch2`)

| Block | Original | StatsPAI | Parity |
|---|---|---|---|
| variable-addition tests: `Ti`, `allwavesm`, `nextwavem` added to pooled and RE probits, `test …=0` | :182–217 | `sp.probit(cluster="pid")`, `sp.panel_probit(method="re", n_quadrature=24)`, `sp.test` | ✅ |
| response probits by wave (`insampm`) → inverse-probability weights | :226 | `sp.probit` per wave, weights in pandas | ✅ |
| IPW probit `[pweight=ipw], cluster(pid)` | :249 | `sp.probit(..., weights="ipw", cluster="pid")` (point estimates equal for any weight type; check the SEs treat them as sampling weights) | ✅ |

### Chapters 4 and 11 (no data)

- Chapter 4 (SHARE vignettes): `oprobit`, `intreg`, `nlcom`, and the `gop`/`hopit` `ml`
  evaluators. With data: `oprobit`, `intreg` (`sp.intreg`), `nlcom` ✅;
  `gop`/`hopit` ⛔ (no generic ML).
- Chapter 11 (ECHP): `poisson`, `nbreg`, `zip`/`zinb` (`vuong`), logit + `ztnb` hurdle, `fmm`
  NB2 mixture, latent-class panel `ml` (`lcnb_pan`, `lchurdle_pan`). With data: Poisson/NB/ZIP/
  ZINB/hurdle ✅ (`sp.zip_model`, `sp.zinb`, `sp.hurdle(count_model="negbin")`), NB mixtures
  and latent-class `ml` ⛔.

## Book-specific pitfalls

- **Long variable lists in globals** (`$xvars`, `$xvars_f`, `$xvarm`, `$xvard`, `$xvarw`,
  `$xstart`, `$xquit`, `$xls`) — copy each definition; the `_f` versions use factor notation and
  change what `margins` reports.
- **`streg` metrics.** `d(exp)`/`d(w)` with `time` are AFT; without `time` they are PH. Lognormal
  and loglogistic are AFT only. `sp.survival.survreg` is AFT: compare only AFT fits; for PH Weibull
  coefficients, convert (β_PH = −p·β_AFT) and say so in `PARITY_NOTES`.
- **Split-sample loops** in Chapter 3/12 use `idq` from the data; same folds on both sides.
- **BHPS `ch7`/`ch8` are wide (230–258 columns)**: read only the needed columns.
- **Old syntax.** `fmm …, mixtureof(gamma)` is the user-written `fmm`; `ztnb` → `tnbreg, ll(0)`;
  `zip …, vuong` is no longer documented in Stata 18 (compute Vuong by hand).

## StatsPAI gaps found while planning

- No `mvprobit` (more than two equations).
- No generalized gamma regression (`gengam2`, `streg, d(ggamma)`).
- No gamma (or other GLM-family) components in `sp.fmm`.
- No Gompertz in `sp.survival.survreg`; no PH-metric parametric survival output.
- No random-effects complementary log-log (`xtcloglog`).
- No generic ML for user evaluators (`gop`, `hopit`, latent-class panel counts).

## Suggested order

1. `ch08` (S) and `ch09` (M), `ch10` (M): panel and probit, mostly ✅.
2. `ch03_ch12` (M): many GLMs; the `fmm` gamma part is ⛔.
3. `ch06` (M), `ch07` (M), `ch05` (S), `ch02` (S).

Overall effort: M (L if the user supplies the Chapter 4 and 11 data).
