# Porting plan: Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R* (2nd ed., 2013)

Status: done (2026-12-08, StatsPAI 1.47.0): 57 compared, 50 ✅, 3 ⚠️,
2 ❌, 2 🎲 (Chapters 4, 7 and 9; Chapter 10 left out, its data are not in
the bundles). See README.md.

The book is mostly about R's spatial classes, I/O and
maps. The port covers the parts that estimate something: Chapter 9
(areal data: Moran's I, SAR/CAR, spatial lag and error models, GM
estimators, Poisson GLM on the NY leukemia tracts) in full, and the few
estimates in Chapters 4, 7 and 10. Most Chapter 9 examples can be checked
against Stata 18's `sp*` commands or a Mata closed form.

## Scope

- Book's code: R only, `original/<chapter>.R` (the book's verbatim
  Sweave-extracted chunks, numbered "code chunk number N") and
  `original/<chapter>_mod.R` (the authors' later updated version, same
  content with newer packages). Port from `<chapter>.R`; consult `_mod.R`
  where a package used in the book is gone (rgdal/maptools → sf).
  Chapters: `hello` 1, `cm` 2, `vis` 3, `die` 4, `cm2` 5, `std` 6, `sppa` 7,
  `geos` 8, `lat` 9, `dismap` 10; plus `die_snow.R`, `dismap_INLA.R`,
  `dismap_WinBUGS.R`, `m1m2.R`.
- Data module: `asdar_data.py` — `read(name)`, `path(name)`, `names()`.
  Key data: `read("lat/NY8_utm18.shp")` → 281 × 17 attribute table
  (`AREANAME, AREAKEY, X, Y, POP8, TRACTCAS, PROPCAS, PCTOWNHOME,
  PCTAGE65P, Z, AVGIDIST, PEXPOSURE, Cases, Xm, Ym, Xshift, Yshift`);
  `path("lat/NY_nb.gal")` → the neighbour list (GAL text: header
  `0 281 unknown unknown`, then for each tract `id n_neighbours` and a
  line of 0-based neighbour ids). The NY models need only the table and
  this file — **no geometry reader is required for Chapter 9**.
- Planned scripts: 4 chapter scripts, about 45 examples; about 30
  checkable against Stata (✅), 3 Monte Carlo (🎲), about 12 not comparable (⛔).
- Out of scope:
  - Chapters 1–3, 5, 6: spatial classes, plotting, raster/vector
    operations, spatio-temporal classes; no estimation. (`cm.R:119`
    `lm(dist ~ speed, cars)` uses R's `cars`; skip.)
  - Chapter 8 (geostatistics, `geos.R`): uses `meuse` from the sp
    package, which is not in the bundles; kriging/variograms have no
    StatsPAI or Stata counterpart. Leave out; note as a gap.
  - Chapter 10's North Carolina SIDS data (`nc`, from spData) and the
    INLA/WinBUGS models: data not in the bundles and Bayesian samplers
    with no Stata equivalent. `dismap/brainNM.RData` cannot be read.
  - Chapter 7 K-functions, kernel intensity (spatstat): no StatsPAI or
    Stata function; they need the point geometry.

## Chapter plan

Script numbers are the book's 2nd-edition chapter numbers.

### ch09_areal_data.py — Modelling Areal Data
Original code: `original/lat.R` (1,190 lines). Data:
`NY8 = read("lat/NY8_utm18.shp")` (281 tracts; row order = GAL ids
0–280), neighbours from `path("lat/NY_nb.gal")`. Syracuse subset
(`AREANAME == "Syracuse city"`, 63 tracts, `lat.R:160`) for the weights
examples.

Build the weights once: parse the GAL file into `{i: [j, ...]}` (a
10-line parser; StatsPAI has no `.gal` reader — gap) and wrap it with
`sp.spatial.W(neighbors)`. Styles used by the book: `"B"` binary, `"W"`
row-standardised, `"C"` globally standardised (`n / S0 · B`).

**Stata side.** Write the 281 × 281 matrix (or edge list) to CSV from
Python. In the do-file: `spset` with an id (`gen id = _n`; `spset id`),
then build the matrix in Mata from the CSV and
`spmatrix spfrommata W = Wm id, normalize(none)` for B, and
`normalize(row)` for W. **Stata's default normalisation is spectral**,
which changes λ/ρ: always pass `normalize()` explicitly.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_card | Neighbour counts / link number for NY_nb and Syracuse subsets | lat.R:69–100, 160–175 | `sp.spatial.W` summary (n, S0, mean links) | Mata row sums | ✅ |
| ex9_2_sy_knn | k-nearest (k=1,2,4) and distance-band neighbours on Syracuse tract centroids (`X, Y` columns) | lat.R:166–175 | `sp.spatial.knn_weights`, `sp.spatial.distance_band` (check signatures) | Mata distance matrix → link counts | ✅ (counts only) |
| ex9_3_moran_sim | Moran's I of uncorrelated / autocorrelated / trend variables on Syracuse (`moran.test`, `lm.morantest`) | lat.R:285–360 | `sp.moran(x, w)` → `.value .expectation .variance .z_score`; `sp.spatial.moran_residuals` for the regression version | Mata closed form of I, E(I), Var(I) under randomisation (and normality for `lm.morantest`) | 🎲 the variables are drawn with `rnorm` (lat.R:296–318): draw once in Python, write CSV, then ✅ on that draw |
| ex9_4_moran_cases | Moran's I of `Cases`, binary weights, randomisation (`moran.test(NY8$Cases, lw_B)`) | lat.R:380–420 | `sp.moran(NY8.Cases, w_B)` (check: `moran.test` default is `randomisation=TRUE`; confirm which variance `sp.moran` reports) | Mata: I = (n/S0)·z'Wz/z'z; E(I) = −1/(n−1); Var under randomisation (Cliff–Ord) | ✅ |
| ex9_4b_moran_norm | same under normality, and with `rank=TRUE` / `alternative` variants | lat.R:390–420 | same | Mata | ✅ |
| ex9_5_moran_mc | Permutation test `moran.mc(nsim=999)` | lat.R:424 | `sp.moran(..., permutations=999, seed=)` | Stata reads the same 999 permutations from CSV and computes I for each in Mata | 🎲 PARITY_MC (same permutations → ✅ on the p-value) |
| ex9_6_boot | Parametric bootstrap under constant risk (`boot(..., sim="parametric")`, Poisson draws with mean r·POP8) | lat.R:431–452 | NumPy Poisson draws, fixed seed | Stata reads the draws | 🎲 |
| ex9_7_eb_moran | Empirical-Bayes Moran permutation test `EBImoran.mc(n=Cases, x=POP8, B weights, nsim=999)`, `set.seed(1234)` | lat.R:499–500 | no StatsPAI function | Mata: Assunção–Reis EB z-scores, then I; permutations read from CSV | 🎲 (statistic ✅ via Mata; p-value on shared permutations) |
| ex9_8_correlog | Spatial correlogram to order 8 (`sp.correlogram(..., style="C")`) | lat.R:506 | no StatsPAI function; compute higher-order neighbours (`nblag`) in Python, then `sp.moran` per lag | Mata per lag | ✅ (I per lag) |
| ex9_9_localmoran | Local Moran I_i, Z_i, p (`localmoran`, style C) | lat.R:581 | `sp.spatial.moran_local(y, w, permutations=0?)` (check it returns analytic Var(I_i)) | Mata closed form (Anselin 1995) | ✅ for I_i; Z_i ✅ if same variance formula |
| ex9_9b_localmoran_sad | Saddlepoint and exact local Moran p-values | lat.R:582–583 | no StatsPAI function | none | ⛔ |
| ex9_10_cr_local | Constant-risk local Moran (I_CR) and its 999 Poisson simulations | lat.R:589–640 | NumPy | Mata for I_CR; draws via CSV | ✅ I_CR, 🎲 p-values |
| ex9_11_ols | `lm(Z ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME)` (book Table: OLS) | lat.R:693–694 | `sp.regress("Z ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME", data=NY8)` | `regress Z PEXPOSURE PCTAGE65P PCTOWNHOME` | ✅ |
| ex9_12_lmmoran | `lm.morantest(nylm, B weights)` | lat.R:708 | `sp.spatial.moran_residuals` (check signature) | Mata closed form (Cliff–Ord residual Moran with E and Var using M=I−X(X'X)⁻¹X'); also `estat moran, errorlag(W)` gives a χ² test (Kelejian–Prucha), not the same statistic | ✅ (Mata) |
| ex9_13_sar_B | `spautolm(..., listw = B)`: SAR error model by ML, binary weights | lat.R:722–723 | `sp.sem(W_B, NY8, formula, row_normalize=False)` | `spregress Z ..., ml errorlag(WB)` with `normalize(none)` | ✅ (β, λ, logLik); check SE type: spautolm reports numerical-Hessian SEs for λ |
| ex9_13b_lr | LR test of λ=0 (`LR1.spautolm`) | lat.R:730 | from logLik of ex9_13 vs OLS | `lrtest` vs `regress` (ML σ²) | ✅ |
| ex9_14_wols | Weighted OLS `lm(..., weights = POP8)` | lat.R:764–765 | `sp.regress(..., weights="POP8")` | `regress ... [aw=POP8]` | ✅ |
| ex9_15_sarw | Weighted SAR `spautolm(..., weights = POP8)` | lat.R:805–806 | `sp.sar(..., weights=)` exists but this is an *error* model with heteroskedastic weights; no StatsPAI option found for weighted SEM | Stata `spregress` has no weights for ML | ⛔ (document R values) |
| ex9_16_car | CAR models `family="CAR"` (unweighted and weighted) | lat.R:835–851 | no StatsPAI CAR function | no Stata command | ⛔ |
| ex9_17_sma, ex9_17b_sarwM | SMA and the Matrix-method SAR (same estimates as ex9_15) | lat.R:857–905 | none | none | ⛔ |
| ex9_18_bp | `bptest(nylm)` (studentized Breusch–Pagan) | lat.R:914 | `sp.het_test` (check that it offers the Koenker studentized version) | `estat hettest, rhs iid` | ✅ |
| ex9_19_hc4 | `coeftest(nylm, vcov = vcovHC(type="HC4"))` | lat.R:921–922 | no HC4 option found in `sp.regress` (hc0–hc3) — gap | Mata HC4 (Cribari-Neto) closed form | ✅ via Mata (Python side: compute HC4 by hand only if StatsPAI lacks it, and report the gap) |
| ex9_20_lmtests | `lm.LMtests(nylm, W row-std, test="all")`: LMerr, LMlag, RLMerr, RLMlag, SARMA | lat.R:929–932 | `sp.lm_tests(formula, NY8, W, row_normalize=True)` | `spatdiag` (SSC) is **not installed**; write the five statistics in Mata (Anselin 1996 formulas) | ✅ |
| ex9_21_lag | Spatial lag model ML `lagsarlm(..., W)` | lat.R:938–939 | `sp.sar(W, NY8, formula, row_normalize=True)` | `spregress Z ..., ml dvarlag(W)` | ✅ |
| ex9_21b_bplag | `bptest.sarlm(nylag)` | lat.R:940 | no StatsPAI function | Mata (BP on lag-model residuals) | ✅ via Mata, ⛔ on the StatsPAI side → gap |
| ex9_22_mixed | Spatial Durbin `lagsarlm(type="mixed")`; LR vs lag (`anova`) | lat.R:959–961 | `sp.sdm(W, NY8, formula)` | `spregress ..., ml dvarlag(W) ivarlag(W: PEXPOSURE PCTAGE65P PCTOWNHOME)`; `lrtest` | ✅ |
| ex9_23_impacts | Direct/indirect/total impacts of the Durbin model with traces; simulated SEs (R=1999) | lat.R:967–976 | `sp.impacts(result, n_sim=1999, seed=)` | `estat impact` (analytical delta-method SEs) | ✅ point impacts; 🎲 SEs (R simulates, Stata uses delta method: record both, no ✅ on SEs) |
| ex9_24_err | Spatial error ML `errorsarlm(..., W)` | lat.R:986–987 | `sp.sem(W, NY8, formula)` | `spregress ..., ml errorlag(W)` | ✅ |
| ex9_25_emixed | Spatial Durbin error `etype="emixed"` | lat.R:994 | `sp.spatial.sdem` (check signature) | `spregress ..., ml errorlag(W) ivarlag(W: ...)` | ✅ |
| ex9_25b_mcmc | `MCMCsamp` posterior draws for the SDEM | lat.R:1002 | none | none | ⛔ |
| ex9_26_gmlag | GM/2SLS lag `sphet::spreg(model="lag", het=FALSE)` | lat.R:1041–1042 | `sp.spatial.sar_gmm(W, NY8, formula, w_lags=?)` (match the instrument set: sphet uses WX, W²X) | `spregress ..., gs2sls dvarlag(W)` (instruments WX, W²X by default — `impower(2)`) | ✅ if instruments match; ⚠️ otherwise, record |
| ex9_27_gmerr | GM error `spreg(model="error", het=FALSE)` | lat.R:1048–1049 | `sp.spatial.sem_gmm(W, NY8, formula)` | `spregress ..., gs2sls errorlag(W)` | ✅ (λ: Kelejian–Prucha GM; check whether sphet's het=FALSE uses the same moment weighting) |
| ex9_28_qreg | Spatial IV quantile regression `qregspiv` (McSpatial) | lat.R:1055 | no StatsPAI function | none | ⛔ |
| ex9_29_gam | GAM with `s(x, y)` (Gaussian, weighted) and LR vs WLS | lat.R:1062–1065 | `sp.gam` exists but mgcv's penalized thin-plate spline + GCV will not reproduce exactly | none | ⛔ |
| ex9_30_pois | Poisson GLM `glm(Cases ~ ... + offset(log(POP8)), family=poisson)` | lat.R:1084 | `sp.poisson("Cases ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME", data=NY8, offset="lnPOP8")` (or `exposure="POP8"`) | `glm Cases PEXPOSURE PCTAGE65P PCTOWNHOME, family(poisson) exposure(POP8)` (Cases is non-integer — use `glm`, not `poisson`) | ✅ (coefficients, SEs, deviance) |
| ex9_31_gamp | Poisson GAM with `s(x,y)` and deviance test | lat.R:1145–1158 | `sp.gam` | none | ⛔ |

### ch04_import_export.py — the estimates in Chapter 4
Original code: `original/die.R`. Data: `read("die/scotland.dat")` (56 × 6,
columns `V1..V6`, named at die.R:248–249 as `District, Observed,
Expected, PcAFF, Latitude, Longitude`; rows are matched to `scot.shp`'s
`ID` at die.R:309–311).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex4_1_smr | SMR `probmap(O, E)$relRisk/100` and the Poisson-Gamma EB smooth `empbaysmooth(O, E)` (DCluster) for Scottish lip cancer | die.R:319–324 | no StatsPAI function; `O/E` and `scipy.stats.poisson.cdf` | `gen smr = O/E`; `poisson()`; EB smooth (Clayton–Kaldor moment estimator) in Mata | ✅ (closed form) |

### ch07_point_patterns.py — Chapter 7, the regressions only
Original code: `original/sppa.R`. Data: `read("sppa/spasthma.shp")`
(1,291 × 9: `Nsmokers, Asthma, HayFever, Age, Gender, roaddist2,
d2source1–3`). The case/control indicator `y` and the factor versions
(`HayFeverf`, `Genderf`, `smoking`) are built in the script — read
`sppa.R` around lines 930–960 and 1220–1226 for the exact recodes.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex7_1_glm | `glm(y ~ HayFeverf, family=binomial)` | sppa.R:1226 | `sp.logit("y ~ C(HayFever)", data=d)` | `logit y i.HayFever` | ✅ |
| ex7_2_gam | `gam(y ~ dist1+dist2+dist3+droads+Genderf+Age+HayFeverf+smoking+s(x1,x2), binomial)`; `x1, x2` are point coordinates | sppa.R:959–971 | coordinates are in the `.shp` geometry, not the table; `sp.gam` | none | ⛔ (also needs a geometry reader) |
| ex7_2b_glm_param | The parametric part without `s(x1,x2)` (not in the book; add only as a ✅ check of the recodes, label it so) | — | `sp.logit` | `logit` | ✅ (optional) |
| ex7_3_kest | K-function differences, envelopes; kernel relative risk; `ppm` | sppa.R:535, 1016–1120 | no StatsPAI function | none | ⛔ |

### ch10_disease_mapping.py — Chapter 10, what the bundled data allow
Original code: `original/dismap.R`. The chapter's main data (`nc` SIDS,
`brainNM`) are not available (see Scope). Port only if the North
Carolina SIDS data are added later (e.g. from the spData package as a
CSV): then `EBest` (Marshall global empirical Bayes, dismap.R:246) and
`EBlocal` (dismap.R:286) are closed forms → Mata ✅, with
no StatsPAI function (gap); `inla(...)` models are ⛔. Until then this
script is a stub that states the data gap; do not fabricate inputs.

## Book-specific pitfalls

- **Weights normalisation**: Stata `spmatrix` normalises spectrally by
  default; spdep uses the style you pass. Pass `normalize(row)` (style
  "W") or `normalize(none)` (style "B"). StatsPAI's `row_normalize`
  defaults to `True` — set it to `False` for the binary-weights models
  (ex9_13).
- **Style "C"** (global standardisation, `n/S0 · B`) is used for local
  Moran and the correlogram. Neither StatsPAI nor Stata has it as an
  option: build the matrix explicitly in Python and Mata.
- **Row/ID order**: `read.gal(..., region.id=row.names(NY8))` maps GAL ids
  0–280 to the 281 rows in file order. `read()` returns the `.dbf` in the
  same order; check `len == 281` and that GAL ids are 0-based.
- **Islands / zero policy**: the Syracuse distance-band neighbours have
  zero-neighbour tracts (`zero.policy=TRUE`, lat.R:267). Stata `spmatrix`
  allows islands; StatsPAI's `W` — check.
- **ML SEs**: spdep `lagsarlm`/`errorsarlm` report asymptotic SEs from an
  analytical or numerical Hessian (`method="eigen"`). Stata `spregress,
  ml` uses OIM. Coefficients ✅ to 1e-6; SEs may need ⚠️ — record which.
- **`sar` vs "SAR"**: spdep `spautolm(family="SAR")` is an *error* model
  (SEM); spdep `lagsarlm` is the *lag* model. StatsPAI names: `sp.sar` =
  lag (ρWy), `sp.sem` = error. Do not mix them up.
- **Impacts**: R simulates impact SEs (`R=1999`); Stata computes delta-method
  SEs. Point impacts must match exactly; SEs cannot.
- **GM lag instruments**: sphet `spreg(model="lag")` uses [X, WX, W²X];
  Stata `gs2sls` uses `impower(2)` by default — the same set, but verify.
- **`Cases` is not an integer** (it is an apportioned count). Stata
  `poisson` refuses non-integer outcomes with a note; use `glm ...,
  family(poisson)`. StatsPAI should accept it — check.
- **Random draws** (ex9_3, ex9_5–ex9_7, ex9_10): the book sets
  `set.seed(987654)` (lat.R:288, 975, 1001) or `set.seed(1234)` (lat.R:423,
  437, 499, 626). R's stream cannot be reproduced in NumPy: draw in Python,
  share via CSV, and quote the book's values only as context.
- **Packages gone from CRAN**: `rgdal`, `maptools`, `McSpatial`
  (`qregspiv`), `sarml`. Use `_mod.R` for the current equivalents where
  they exist.

## StatsPAI gaps found while planning

- No reader for GAL/GWT neighbour files (`read.gal`, `read.gwt2nb`).
- No CAR or SMA spatial models; no weighted (heteroskedastic) SAR error model.
- No HC4 option in `sp.regress` (only hc0–hc3 seen in the source).
- No Breusch–Pagan test for spatial-lag model residuals (`bptest.sarlm`).
- No saddlepoint/exact local Moran tests; no empirical-Bayes Moran.
- No empirical-Bayes rate smoothers (`EBest`, `EBlocal`) or `probmap`.
- No spatial correlogram helper (higher-order neighbours `nblag`).
- No K-function / point-pattern tools (spatstat equivalents) — low priority.
- Confirm that `sp.moran` reports the randomisation variance (spdep
  default) and that `sp.spatial.moran_local` returns the analytic variance.

## Suggested order

1. GAL parser + weight matrices + the CSV/Mata hand-off to `spmatrix` (S).
   Check the 281 × 281 matrix's row sums against R's `card(NY_nb)` counts
   from the GAL file.
2. ch09: OLS, Moran (analytic), lag / error / Durbin ML models, LM tests,
   Poisson GLM — the core ✅ block (M).
3. ch09: GM estimators, impacts, local Moran, correlogram (M).
4. ch09: Monte Carlo pieces via CSV (S).
5. ch04 SMR and ch07 logit (S). ch10 stub (S).
Overall: M.
