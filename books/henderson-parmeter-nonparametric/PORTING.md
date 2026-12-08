# Porting plan: Henderson & Parmeter, *Applied Nonparametric Econometrics* (Cambridge, 2015)

**Status: done (2026-12-08).** 7 scripts (ch01, ch02, ch04, ch05, ch08,
ch09, ch10), 68 results checked against Stata 18: 66 ✅, 0 ⚠️, 2 ❌ (the
CES fit, where neither `sp.nls` nor `nl` reaches the minimum), 0 🎲.
StatsPAI 1.47.0. Where the work differs from the plan below:

- No ch06 or ch11 script: Chapter 6 is tests only, and the authors' Chapter
  11 code fits no parametric panel model, so neither has a checkable
  result. Both are listed as not covered in the README.
- ch09 holds only the linear null models (with and without the trend).
- `age.income` was added to `anp_data.py` from SemiPar 1.0-4.2.
- The CV bandwidths are computed in NumPy (`hpfit.py`) with a downhill
  search from the rule of thumb on a grid, then Brent's method, standing in
  for the authors' `bobyqa`; a global grid minimum gave degenerate
  bandwidths.
- The bootstraps are no longer 🎲: the Mammen multipliers are shared, and
  the bootstrap standard errors are compared as full vectors (one per
  observation), with ✅ throughout.
- No histogram counts (sec2_1_hist): plots only.

The plan as written before the port:

The book teaches kernel density and kernel regression,
with tests, semiparametric, IV, panel and constrained estimators. Its
examples run on Penn World Table growth data, written in the authors' own
R functions. StatsPAI covers the parametric benchmarks and one-dimensional
kernel smoothing, but very little of the rest. This plan therefore marks
which parts can be checked against Stata and which can only be documented.

## Scope

- **Book's code.** R by the authors, from the book's replication page:
  - 12 drivers `original/chapter1.replicate.R` … `chapter12.replicate.R`
    (6,543 lines).
  - Procedure files `original/sourcecode/chapter2–11.code.R`, `bump.r`
    (Silverman's test), `cons_lib.R` (constrained estimation, Chapter 12)
    and `table.R` (8,865 lines).
  - Chapter 3 calls the `np` package (`npudens`, `npcdens`); Chapter 12
    calls `np` and `quadprog`; Chapter 5 calls `micEconCES::cesEst`.
    Everything else is hand-written: kernels, local-constant / -linear /
    -quadratic estimators (LCLS, LLLS, LQLS), LSCV/AICc and LCV bandwidth
    selection, wild bootstraps, and tests.
  - Seed: `set.seed(123456)` in each driver; bootstraps use `B.se <- 399`.
- **Data module.** `anp_data.py` has four data sets:

  | Data set | Size | Content |
  |---|---|---|
  | `co2.emissions` | 152 × 2 | Chapter 1 |
  | `anglin.gencay.1996` | 546 × 12 | Chapter 1 |
  | `hp.data` | 1,244 × 12 | Penn World Table / Barro–Lee panel: `code`, `year`, `region`, `y`, `l`, `k`, `h`, …; Chapters 2–9, 11, 12 |
  | `hp.data.chapter10` | 1,127 × 14 | Chapter 10 |

  **Missing:** SemiPar's `age.income`, which `chapter1.replicate.R:54-56`
  loads with `data(age.income)`. Before porting `sec1_2`, add it to
  `anp_data.py` from the CRAN mirror `cran/SemiPar` (an archived package;
  pin a tag).
- **Planned scripts.**
  - 9 scripts: ch01, ch02, ch04, ch05, ch06, ch08, ch09, ch10 and ch11.
  - Chapters 3, 7 and 12 get no script. They have no StatsPAI function and
    no Stata command, so there is nothing to check.
  - About 70 examples. About 25 can be checked against Stata (✅), about 10
    are bootstraps (🎲) and about 35 are not comparable (⛔), to be
    documented with the R output.
- **Out of scope.**
  - Figures, except where the plotted values are the result (densities on
    a grid).
  - Chapters 3, 7 and 12 (above). Each should get a one-paragraph note in
    the README pointing to `np`.
  - Bandwidth selection by LSCV/LCV/AICc as a checked quantity: Stata
    has no LSCV for `kdensity`/`lpoly`, and `npregress`'s CV differs.
    Bandwidths are therefore computed once in Python and passed to both
    sides as fixed numbers.

## How parity works for this book

Kernel estimates are deterministic once the kernel and the bandwidth are
fixed. The rule for every nonparametric row:

1. Compute the bandwidth in Python, by rule of thumb or with the authors'
   criterion translated to numpy.
2. Save it, then give it to both StatsPAI and Stata (`bwidth()`).
3. Compare the fitted values on a saved grid or at the sample points.

Kernels:
- The authors' Epanechnikov is 0.75(1−u²) on |u| ≤ 1. This is
  `sp.kdensity(kernel="epanechnikov")` (checked: K(0) = 0.75) and Stata's
  **`epan2`**. Stata's `epanechnikov` is the √5-scaled version: do not use
  it.
- Biweight and Gaussian match by name.
- **Triweight** exists in neither StatsPAI nor Stata `kdensity`/`lpoly`:
  ⛔.

Multivariate kernel regression (LCLS/LLLS on k and h) can be checked in
Stata with `npregress kernel …, estimator(constant|linear)
kernel(gaussian|epan2) bwidth(H, copy)`. StatsPAI has **no** multivariate
kernel regression, so these rows are ⛔ (gap) until it has one. The Stata
numbers are still worth producing: they verify the numpy translation of the
authors' code.

## Chapter plan

Book chapters = file numbers (1–12).

### ch01_introduction.py — Introduction
Original: `original/chapter1.replicate.R:1-151`.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec1_1_co2 | Gaussian KDE of per capita CO₂ 1960 and 2005, bandwidth 1.06·sd·n^(−1/5) (Figure 1.x) | chapter1.replicate.R:23-50 | `sp.kdensity(d, "pcemission.1960", bandwidth=h, kernel="gaussian", grid=...)` | `kdensity pcemission1960, kernel(gaussian) bwidth(h) at(grid)` | ✅ |
| sec1_2_ullah | log income on age: quadratic OLS and LCLS (Ullah 1985 example) | chapter1.replicate.R:51-80 | `sp.regress("log_income ~ age + I(age**2)")`; `sp.lpoly(degree=0, kernel="gaussian", bandwidth=h)` | `regress`; `lpoly y age, degree(0) kernel(gaussian) bwidth(h) at(age) nograph` | ✅ once `age.income` is added (else ⛔) |
| sec1_3_ag_lcls | log price on log lot size (Anglin–Gencay), LCLS at the LSCV bandwidth | chapter1.replicate.R:81-117 | `sp.lpoly(degree=0, ...)` with the bandwidth from Python | `lpoly …, degree(0) bwidth(h)` | ✅ (fit); LSCV value ⛔ |
| sec1_3_ag_boot | wild-bootstrap SEs, B = 399 | chapter1.replicate.R:118-151 | numpy loop over `sp.lpoly` | draws saved, Stata loops `lpoly` | 🎲 → ✅ with shared draws |

Effort: S.

### ch02_density_univariate.py — Univariate Density Estimation
Original: `original/chapter2.replicate.R:1-294`, `sourcecode/chapter2.code.R`
(kernels, `kdensity`, `lcv`, `lscv`).

Data: `hp.data`, output per worker y/l divided by its overall mean, for the
years 1960, 1975, 1990 and 2005.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec2_1_hist | histograms by year (bin counts) | :40-50 | `np.histogram` | `twoway histogram` (counts via `egen cut`) | ✅ (counts) |
| sec2_2_rot_ep / _bi / _gau | rule-of-thumb KDEs for 4 years, Epanechnikov, biweight, Gaussian | :51-73 | `sp.kdensity(..., kernel=k, bandwidth=h_rot)` | `kdensity …, kernel(epan2/biweight/gaussian) bwidth(h)` | ✅ |
| sec2_2_rot_tri | the same, triweight | :51-73 | no StatsPAI function (no triweight kernel) | no Stata kernel | ⛔ |
| sec2_3_lcv / sec2_3_lscv | likelihood CV and least-squares CV bandwidths, and the KDEs at them | :74-177 | no StatsPAI function (bandwidth selectors: `bw_method` = silverman/stata/scott only); KDE at the selected h is ✅ | `kdensity …, bwidth(h)` | bandwidth ⛔; density ✅ |

Effort: S.

### ch04_density_testing.py — Testing in Density Estimation
Original: `original/chapter4.replicate.R:1-208`,
`sourcecode/chapter4.code.R`, `bump.r`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec4_1_equality | Li (1996) equality of densities 1960 vs 2005; OECD vs non-OECD (bootstrap) | no StatsPAI function | none built in | ⛔ |
| sec4_2_normal | test of a Gaussian parametric density | no StatsPAI function | none | ⛔ |
| sec4_3_indep | independence test | no StatsPAI function | none | ⛔ |
| sec4_4_symmetry | symmetry about the mean | no StatsPAI function | none | ⛔ |
| sec4_5_silverman | Silverman multimodality test, with and without calibration | no StatsPAI function | none | ⛔ |
| sec4_6_kde_groups | KDEs behind the figures (1960/2005, OECD/non-OECD) | `sp.kdensity` | `kdensity` | ✅ |

Effort: S. This is a documentation script: port the authors' test
statistics to numpy only if StatsPAI plans to add them. Otherwise show the
R p-values from the replication code as text.

### ch05_regression.py — Regression
Original: `original/chapter5.replicate.R:1-2405` (Tables 5.2 at :213,
5.7 at :639, 5.5 at :983, 5.4 at :1935), `sourcecode/chapter5.code.R`
(`lcls`, `llls`, `lqls`, `*.lscv`, `*.aicc`, `*.counter`).

Data: `hp.data`, complete cases. y, k and h are each divided by their
mean; x = (k, h).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_2_cd | Cobb–Douglas y = a1·k^a2·h^a3 by NLS (start 0.1, 0.9, 0.1); shares and RTS | :52-63 | `sp.nls("y ~ a1*k**a2*h**a3", d, start={...})` | `nl (y = {a1=0.1}*k^{a2=0.9}*h^{a3=0.1})` | ✅ |
| ex5_2_ces | CES by `cesEst` | :64-78 | `sp.nls` with the CES formula (same parameterisation as micEconCES) | `nl (y = {g}*({d}*k^(-{r}) + (1-{d})*h^(-{r}))^(-{nu}/{r}))` | ✅ (cesEst's default is Levenberg–Marquardt on the same SSR; check that it converged to the same point) |
| ex5_2_gq / ex5_2_gl | generalised quadratic and generalised Leontief by OLS | :79-100 | `sp.regress` | `regress` | ✅ |
| ex5_2_boot | wild-bootstrap SEs of shares and RTS, B = 399 | :101-235 | numpy loop | shared draws, Stata loop | 🎲 → ✅ with shared draws |
| ex5_4_lcls / ex5_5_llls / ex5_7_lqls | LCLS, LLLS, LQLS at LSCV and AICc bandwidths: gradients, shares, RTS (mean, quartiles) | :367-1935 | no StatsPAI function (no multivariate kernel regression) | `npregress kernel y k h, estimator(constant/linear) kernel(gaussian) bwidth(H, copy)`; LQLS has no Stata command | ⛔ (gap). Stata checks the numpy port of LCLS/LLLS. |
| ex5_x_boot | bootstrap SEs of the nonparametric gradients | | no StatsPAI function | `npregress, vce(bootstrap)` (pairs, not wild) | ⛔ |

Effort: L, because the file is long. Only the parametric part (S) is
checkable.

### ch06_regression_testing.py — Testing in Regression
Original: `original/chapter6.replicate.R:1-503` (Tables 6.1 :125,
6.2 :163, 6.3 :192, 6.5 :339, 6.6 :383), `sourcecode/chapter6.code.R`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| ex6_1_ullah | Ullah (1985) specification test of CD/CES/GQ/GL against LCLS/LLLS/LQLS, bootstrap | no StatsPAI function | none | ⛔ |
| ex6_2_liwang | Li–Wang (1998) test | no StatsPAI function | none | ⛔ |
| ex6_3_lv / ex6_3_zheng | Lavergne–Vuong omitted variables; Zheng (2009) heteroskedasticity | no StatsPAI function | none | ⛔ |
| ex6_5 / ex6_6 | density tests on regression output (Tables 6.5–6.6) | no StatsPAI function | none | ⛔ |
| ex6_0_param | the parametric fits the tests start from (same as ch05) | `sp.nls`, `sp.regress` | `nl`, `regress` | ✅ |

Effort: M if documented only.

### ch08_mixed_regression.py — Regression with Discrete Covariates
Original: `original/chapter8.replicate.R:1-604` (Table 8.4 :599),
`sourcecode/chapter8.code.R`.

Data: `hp.data`. Continuous k and h; unordered `region`; ordered `year`.

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_1_gq | GQ with region and year dummies, OLS | :75-118 | `sp.regress("y ~ … + C(region) + C(year)")` | `regress … i.region i.year` | ✅ |
| ex8_1_gq_boot | wild bootstrap of the GQ SEs | :119-149 | numpy | shared draws | 🎲 |
| ex8_4_llls | LLLS with Li–Racine discrete kernels, LSCV bandwidths: gradients, shares, RTS, % significant | :150-599 | no StatsPAI function | `npregress kernel y k h i.region i.year, bwidth(H, copy)` (Li–Racine kernels for factor variables) | ⛔ (gap). Stata checks the numpy port. |

Effort: M.

### ch09_semiparametric.py — Semiparametric Regression
Original: `original/chapter9.replicate.R:1-405` (Tables 9.1 :187,
9.2 :384), `sourcecode/chapter9.code.R`. Note: its `plm()` is the authors'
partially linear model, not R's plm package.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| ex9_1_param | linear y on x (+ time trend) | `sp.regress` | `regress` | ✅ |
| ex9_1_plm | Robinson partially linear model, z = time trend, LCLS/LLLS, ROT/LSCV | no StatsPAI function (`sp.dml` is a different estimator) | `plreg`/`semipar` (SSC), **not installed** | ⛔ |
| ex9_1_si | single-index model | no StatsPAI function | none | ⛔ |
| ex9_1_add | additive model (kernel backfitting) | `sp.gam` is penalised splines, not the same estimator | none | ⛔ |
| ex9_2_spec | specification tests (Ullah; Horowitz–Härdle), bootstrap | no StatsPAI function | none | ⛔ |

Effort: S (documentation).

### ch10_iv.py — Instrumental Variables
Original: `original/chapter10.replicate.R:1-263` (Table 10.3 :148),
`sourcecode/chapter10.code.R`.

Data: `hp.data.chapter10` (1,127 rows; `k1` is lagged capital).

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_3_iv | parametric IV, y on k and h, k instrumented by k1 | :149 | `sp.ivreg("y ~ h + (k ~ k1)", d)` | `ivregress 2sls y h (k = k1)` | ✅ |
| ex10_3_cf | nonparametric control-function IV: first-stage LLLS residuals, second stage on (X, V̂), pairs-bootstrap bandwidths | :30-147 | `sp.kernel_iv` exists, but only for one treatment and one instrument, without h as a control: not the same estimator | none | ⛔ (gap: multivariate kernel IV) |
| ex10_3_trim | the same with extreme values trimmed | :230-263 | — | — | ⛔ |

Effort: S.

### ch11_panel.py — Panel Data
Original: `original/chapter11.replicate.R:1-932` (Tables 11.3 :121,
11.1/11.2 :919-923), `sourcecode/chapter11.code.R`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| ex11_3_pooled_lcls / _llls | pooled LCLS/LLLS, LSCV; gradients, shares, RTS; bootstrap | no StatsPAI function | `npregress kernel` at fixed H | ⛔ (gap) |
| ex11_3_re_llwls | random-effects local-linear WLS (Baltagi Ω) | no StatsPAI function | none | ⛔ |
| ex11_3_wang | Wang (2003) RE estimator | no StatsPAI function | none | ⛔ |
| ex11_3_hcl | Henderson–Carroll–Li (2008) FE estimator | no StatsPAI function | none | ⛔ |
| ex11_0_param | parametric FE/RE benchmark (if the text shows one) *(guess)* | `sp.panel(method="fe"/"re")` | `xtreg` | ✅ |

Effort: S (documentation).

### Chapters 3, 7, 12 — no script
- **Ch 3 (multivariate and conditional densities).** `np::npudens` and
  `npcdens` (`chapter3.replicate.R:46-242`). StatsPAI has no bivariate or
  conditional KDE, and Stata has none built in. ⛔.
- **Ch 7 (discrete densities).** Aitchison–Aitken / Li–Racine kernels
  (`chapter7.replicate.R`). ⛔.
- **Ch 12 (constrained regression, Table 12.1).** Racine–Parmeter–Du
  constraint weighting with `quadprog` (`chapter12.replicate.R:1-304`,
  `cons_lib.R`). ⛔.

## Book-specific pitfalls

- **Kernel definitions.** See "How parity works". Stata `epan2` is the
  book's Epanechnikov. Gaussian is the default in most drivers
  (`kernel = "gaussian"` at the top of each).
- **Scaling.** Chapters 5, 8 and 11 divide y, k and h by their means, or
  scale for LSCV, before estimating, then scale back. Reproduce the order
  exactly.
- **Sorting.** Chapters 1 and 2 sort the data before estimating, so the
  "fitted values" are on sorted x. Compare on the same order.
- **Leave-one-out.** `lcls(..., loo=1)` is used only inside the CV
  criteria. The reported fits are not leave-one-out, and neither are
  Stata's `predict` fits after `lpoly`/`npregress`.
- **Rule of thumb.** The authors use 1.06·sd·n^(−1/5). StatsPAI's
  `bw_method="silverman"` is 0.9·min(sd, IQR/1.34)·n^(−1/5): pass the
  bandwidth explicitly.
- **Bootstraps.** These are wild bootstraps (Mammen two-point weights in
  `chapter5.code.R`) with B = 399 and `set.seed(123456)`. R draws cannot be
  reproduced. Draw in Python, save the weights, and loop in Stata on the
  same weights, or mark 🎲 and use `PARITY_MC`.
- **`npregress` bandwidth.** `bwidth(H, copy)` takes the mean-function
  bandwidths. For the linear estimator Stata also needs derivative
  bandwidths (`bwidth(… , copy)` with both rows): set them equal.

## StatsPAI gaps found while planning

- No multivariate kernel regression (local-constant / local-linear in
  several continuous regressors), nor mixed continuous/discrete kernels
  (Li–Racine). Stata's equivalent is `npregress kernel`.
- No local-quadratic regression in several variables (LQLS).
- No data-driven bandwidth selectors for KDE or kernel regression: LSCV,
  likelihood CV, AICc (Hurvich–Simonoff–Tsai).
- No triweight kernel in `sp.kdensity` / `sp.lpoly`.
- No multivariate or conditional kernel density (`np::npudens`,
  `npcdens`); no discrete-data kernel density.
- No nonparametric tests: density equality (Li 1996), symmetry,
  independence, Silverman multimodality, Ullah (1985) and Li–Wang (1998)
  specification tests, Lavergne–Vuong omitted variables, Zheng
  heteroskedasticity.
- No semiparametric estimators: Robinson partially linear, single index,
  kernel additive models.
- `sp.kernel_iv` takes one treatment and one instrument, with no extra
  regressors: no multivariate nonparametric IV.
- No nonparametric panel estimators (local-linear RE WLS, Wang 2003,
  Henderson–Carroll–Li 2008 FE).
- No shape-constrained kernel regression (Racine–Parmeter–Du).

## Suggested order

1. ch05 parametric part (S): CD/CES by `sp.nls` vs `nl`, GQ/GL by OLS.
2. ch01, ch02 (S): KDE and 1-D LCLS at fixed bandwidths.
3. ch08 parametric part, ch10 parametric IV (S).
4. ch04, ch06, ch09, ch11 as documentation scripts (M in all), with the R
   numbers as text and ⛔ rows. Do the nonparametric numpy ports only if
   the user wants Stata-checked translations ahead of StatsPAI support.
