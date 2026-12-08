# Porting plan: Bauwens, Lubrano & Richard, *Bayesian Inference in Dynamic Econometric Models*

Status: done (2026-12-08, StatsPAI 1.47.0): 3 chapter scripts, 27 compared, 27 ✅, 0 ⚠️,
0 ❌, 0 🎲 (see `parity/PARITY.md` and the book's README). Where the port departs from the
plan below:

- One script for Chapter 7, `ch07_heteroskedasticity_arch.py`, in place of
  `ch07_heteroskedasticity.py` and `ch07_arch.py`: `tools/compare.py` maps a script to
  `parity/stata_results/<first four characters>.csv`, so two `ch07_*` scripts would share
  one Stata file and report each other's examples as missing.
- The two samplers (`ex7_1_beta`, `ex9_2_post`) are compared exactly, not as 🎲: NumPy draws
  the random numbers once (`bld_data.random_numbers`), Mata reads them, and both sides make
  the same draws. The book's sampled values are printed beside them.
- `ex7_3_mle`, `ex7_5_mle` and `ex7_6_mle` are compared (✅), not ⛔: the GAUSS likelihoods
  are maximised by `scipy.optimize` (`bldfit.ml_fit`) and by Mata `optimize()`, both
  conditional on the first observations as the book is. There is no StatsPAI side.
- `ex7_6_post`, `ex9_1_brp` and `ex9_2_joh_seas` are not compared (listed under "Not
  covered"); `ex7_1_desc` compares mean, sd, min and max of the 20 columns.
- `ex9_2_post` samples the intended posterior: the book's `POST` never sets `beta[3,2]`
  (its γ_f is the prior). The imports program's `log` is base 10, kept.
- Chapter 8: the GNP column of `FIG5C8.DAT` is 100·Δ₄ log GNP shifted by one quarter;
  `ex8_2` records both alignments.

A graduate text (Oxford UP, 1999) on Bayesian inference for regression,
ARCH/GARCH, unit roots and cointegration, with low-dimensional numerical integration and
griddy-Gibbs sampling. The port covers the GAUSS programs the authors publish (Chapters 7
and 9) and the Chapter 8 data.

## Scope

- **Book's code.** GAUSS programs in `original/`, one folder per zip file from the authors'
  page:
  - `Ch7CDA/CDAH.G` (174 lines), for §7.2.4, with its output `CDAWD.OUT`;
  - `Ch7ARCH/`: `ARCH.prg`, `ARCHA.prg`, `GGARCH.prg`, `GGARCHS.prg` and `ARCHTEST.g`, with
    their `.OUT` files (§7.3.5, §7.3.6, §7.6.3);
  - `Ch8/`: a read-me only, no programs;
  - `Ch9Money/`: `CVAR.PRG`, `Cres.prg`, the BRP input `Bmbook.dat` and the outputs (§9.3.5.1);
  - `Ch9Imports/`: `CVAR.PRG`, `CRES.PRG` and `CRES.OUT` (§9.3.5.2);
  - `AppendixB/`: random-number generators.
  - The other chapters have no published code.
- **Data module:** `bld_data.py`. It provides `wd`, `excusdgm`, `france_consumption`,
  `fig5c8`, `usargdp`, `usaipi`, `money_demand` and `imports` (sizes in the README).
- **Planned scripts:** 4 chapter scripts, 29 examples.
  - ✅ 21 are deterministic: OLS/WLS, quadrature and modes, data construction.
  - 🎲 2 are simulated.
  - ⛔ 6 cannot be compared.
- **Key point: most of this book is deterministic.** Its posteriors have 1, 2 or 4 free
  parameters and are computed by trapezoid or Simpson rules. Port them as quadrature on the
  same grid, in NumPy and in Stata Mata, and the numbers agree to rounding error.
  - Where the book used griddy-Gibbs (GGARCH, CVAR), a quadrature over the same box is still
    feasible for up to 4 parameters. It gives the exact posterior moments; the book's values
    then match only within its Monte Carlo error. Compare NumPy with Mata exactly, and the
    book within MC error (give that tolerance in `PARITY_NOTES`).
- **StatsPAI has no function** for these posteriors (heteroskedasticity of known form;
  ARCH posteriors; the cointegration posterior kernel). The scripts must therefore build
  them from NumPy plus StatsPAI building blocks (`sp.regress` for OLS/WLS). Mark each such
  cell "no StatsPAI function — hand-coded" and log it as a gap; do not hide it.
- **Out of scope:**
  - `AppendixB/*.prg`: random-variate generators, with nothing to compare.
  - The BRP poly-t runs (`Ch9Money/Bmbook.dat`, `Xbrp.BAT`): BRP is a DOS executable.
  - The Chapter 8 models, which have no code.

## Chapter plan

Chapter numbers are the book's. Chapter 7 is split into two scripts.

### ch07_heteroskedasticity.py — §7.2.4, end-use electricity demand with variance ∝ DTOT^γ

- Original code: `original/Ch7CDA/CDAH.G` (output `CDAWD.OUT`).
- Data: `read("wd")`, 282×20.
  - Reorder the columns as in CDAH.G:29: `z = zu[., 1 6 13:18 2 4 19 20 7:11 3 5 12]`.
  - y = z[,1]/100. The regressors are xu = z[,2:20]; DTOT = the sum of xu columns 1–11,
    computed **before** xu is divided by 100 (lines 34-37). Then xu = xu/100.
  - k = 19, with **no constant**; ν = 282 − 19 = 263.
- Posterior kernel of γ (PO_GA, lines 134-150): the data are weighted by w = DTOT^(−γ/2),
  and the kernel is exp(Σ ln w + ½ ln|(X'X)⁻¹| − (ν/2) ln s), where s is the weighted RSS.
- Integration: γ ∈ [0.5, 1.3], M = 66 points, trapezoid rule (lines 44-66).
- Draws: n = 2000 draws of (γ, β). Draws with any of β₂…β₁₁ ≤ 0 are rejected; the
  rejection rate is 94.44% (lines 86-122). The GAUSS seed is `rndseed 13579`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_desc | mean, sd, min, max of the 20 reordered columns | CDAH.G:30-31 | pandas | `summarize` | ✅ |
| ex7_1_wls | WLS with γ = 1 (the original paper's case) | CDAH.G:10-11, 96-108 | `sp.regress("y ~ 0 + x1 + ... + x19", data=d, weights="w1")` with w1 = 1/DTOT | `regress y x1-x19 [aw=1/dtot], noconstant` | ✅ |
| ex7_1_gamma | E(γ\|y) = 0.9070, sd 0.1054 (trapezoid) | CDAH.G:43-69; CDAWD.OUT:3 | no StatsPAI function — hand-coded NumPy, with `sp.regress` for each weighted RSS | Mata: the same 66-point grid | ✅ (NumPy = Mata to 1e-8; book to 4 digits) |
| ex7_1_beta_untr | untruncated E(β\|y) = Σ_γ wt·p(γ)·b(γ) | derived from CDAH.G:96-108 | hand-coded NumPy | Mata | ✅ |
| ex7_1_beta | truncated (β₂…β₁₁ > 0) posterior means, sds and corr(γ, β) from 2000 draws | CDAH.G:86-128; CDAWD.OUT:7-26 | hand-coded NumPy sampler | Mata sampler; or Stata reads the NumPy draws | 🎲 (NumPy vs book within MC error; NumPy draws passed to Stata give an exact check of the summaries) |

### ch07_arch.py — §7.3.5, §7.3.6, §7.6.3: ARCH and GARCH for the USD/DM exchange rate

- Original code: `original/Ch7ARCH/ARCH.prg`, `ARCHA.prg`, `GGARCH.prg`, `GGARCHS.prg`,
  `ARCHTEST.g` and their `.OUT` files.
- Data: `read("excusdgm")`, 378 months. `d_rate` is the first difference and `rate` the
  level.
  - All programs divide by sd(d_rate) = 0.05576 (n−1 divisor, GAUSS `stdc`).
  - ARCH.prg uses only `d_rate` and drops the first p = 3 rows (375 used).
  - GGARCH, GGARCHS and ARCHTEST regress Δy_t on y_{t−1} and Δy_{t−1}, with no constant
    (377 rows; the ARCH part drops 3 more, leaving 374).
- ARCH weights (`pond`): w_j = 2(p+1−j)/(p(p+1)), so for p = 3 they are (1/2, 1/3, 1/6).
  - In ARCH.prg h_t = ω + 2α·Σ w_j y²_{t−j} (line 72).
  - In GGARCH.prg h_t = ω + α·Σ w_j u²_{t−j} (line 237).
  - The factor 2 differs between the programs. Keep each program's own definition.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_3_desc | scale 0.05576; mean, variance and "kurtosis" 3·m₄/m₂² = 19.29 of the scaled series | ARCH.prg:15-44; ARCH.OUT:3-4 | pandas | `summarize`, Mata | ✅ |
| ex7_3_post | formula 7.43: E and sd of α and ω, their covariance and correlation, truncated kurtosis, by 2-D Simpson on α ∈ [0.15, 0.75], ω ∈ [0.15, 0.65], 33 points | ARCH.prg:46-200; ARCH.OUT:11-17 | no StatsPAI function — hand-coded NumPy | Mata, the same grid and weights | ✅ |
| ex7_3_free | anchor: unconstrained ARCH(3) on the scaled series | — | `sp.garch(y, p=0, q=3, mean=False)` | `arch y, noconstant arch(1/3)` | ✅ |
| ex7_3_mle | MLE of the fixed-weight ARCH(3) (α·w_j lags) | ARCH.prg:64-76 (likelihood) | no StatsPAI function (`sp.garch` has no constraints across lags) | `constraint 1 [ARCH]L2.arch = (2/3)*[ARCH]L1.arch`, `constraint 2 [ARCH]L3.arch = (1/3)*[ARCH]L1.arch`, `arch y, noconstant arch(1/3) constraints(1 2)` | ⛔ (Stata only; see the presample pitfall) |
| ex7_4_archa | formula 7.49, approximate method: E(b\|y) = (−0.001571, 0.3403), E(α) = 0.6919, E(ω) = 0.4146, by Simpson | ARCHA.prg:30-160; ARCHA.OUT | hand-coded NumPy | Mata | ✅ |
| ex7_5_mle | formula 7.48: MLE of regression with ARCH, b = (0.4023, 0.6792, −0.001271, 0.3029), se (0.05185, 0.1362, 0.0006606, 0.05797) | GGARCH.prg:30-60, 247-265; GGARCH.OUT:36-37 | no StatsPAI function | `ml model lf` with an evaluator that copies `lfgarch` (conditional on the first 3 rows); or `arch dy L.rate L.dy, noconstant arch(1/3) constraints(1 2)` | ⛔ (Stata `ml` reproduces the book; no sp side) |
| ex7_5_post | griddy-Gibbs posterior means (0.4134, 0.7022, −0.0012, 0.2986), 500 draws | GGARCH.prg:71-160; GGARCH.OUT:55-63 | hand-coded NumPy: a 4-D Simpson on the OUT file's bounds, 33⁴ ≈ 1.19M likelihood evaluations, vectorised | Mata, the same grid | ✅ NumPy = Mata; book within MC error |
| ex7_6_mle | formula 7.64: Student-t GARCH(1,1) MLE, b = (0.000236, 0.2674, 0.4908, ν = 1.779, −2.77e-5, 0.3086) | GGARCHS.prg:230-300; GGARCHS.OUT | no StatsPAI function (ν < 2; see pitfalls) | `ml model lf` with the GGARCHS density | ⛔ |
| ex7_6_post | 6-parameter griddy-Gibbs, 1000 draws | GGARCHS.prg; GGARCHS.OUT:66-74 | no StatsPAI function | none | ⛔ (document the book values) |
| ex7_7_ols | first-stage OLS of Δy on y_{t−1} and Δy_{t−1}, no constant | ARCHTEST.g:15-24 | `sp.regress("dy ~ 0 + ylag + dylag", data=d)` | `regress dy L.rate L.dy, noconstant` (on the scaled series) | ✅ |
| ex7_7 | §7.6.3 p. 229 test: OLS of û²_t on a constant, the standardised Pxtt and 3 lags of û²; coefficients 0.565753, −0.180915, 0.114533, 0.103522, 0.163966; F(3,369) = 8.403 | ARCHTEST.g:25-40; ARCHTEST.OUT | `sp.regress`, then `sp.test(res, "u2l1 = u2l2 = u2l3 = 0")` (check the `sp.test` syntax) | `regress u2 pxtt u2l1-u2l3`, `test u2l1 u2l2 u2l3` | ✅ |

### ch08_data.py — Chapter 8 data (no programs)

- Original: `original/Ch8/Readme.txt`.
- Data: `read("france_consumption")`, `read("fig5c8")`, `read("usargdp")`, `read("usaipi")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1 | §8.5.1: log Y = log RD − log PC; summaries of log C and log Y over the 172 quarters with RD | Ch8/Readme.txt:7-17 | pandas | `generate`, `summarize` | ✅ |
| ex8_2 | §8.5.2: rebuild Δ₄GNP from `usargdp`, and Δ₄IPI from quarterly averages of `usaipi`; compare with `fig5c8` (max abs diff) | Ch8/Readme.txt:20-36 | pandas | `tsset`, `collapse`, `S4.` | ✅ if the rebuild matches; find out whether Δ₄ is in logs, percent or levels, and record it |

### ch09_cointegration.py — §9.3.5: Bayesian cointegration (money demand; import demand)

- Original code:
  - `original/Ch9Money/CVAR.PRG` (285 lines), `Cres.prg` (326), `CVAR.OUT`, `Cres.out`;
  - `original/Ch9Imports/CVAR.PRG` (310), `CRES.PRG` (358), `CRES.OUT` (841).
- Money data: `read("money_demand")`, 30 annual observations.
  - m = ln money − ln cpi; y = ln gnp; r = ln(1 + ir/100).
  - Y = (Δm, Δy, Δr); Z = (m, y, r)_{t−1}; X = (1, Δm, Δy, Δr)_{t−1}.
  - The first 2 rows are trimmed, leaving t = 28 (CVAR.PRG:9-27).
- Imports data: `read("imports")`, 81 quarters.
  - m = log im; pd = log pdo; pu = log pmu; ex = log exr; y = log yy − pd.
  - Z = (m, y, pu−pd, ex+pu−pd, pd)_{t−1}; Y = Δ(m, y, pu, ex, pd).
  - X = (1, q1, q2, q3, and lags 1–3 of each Δ). The first 4 rows are trimmed, leaving t = 77.
  - Rank r = 2 (Imports CVAR.PRG:9-57).
- Posterior kernel (flat prior), CVAR.PRG:195-204: log p(θ) = l0·ln(β'W0β) − l1·ln(β'W1β).
  - l1 = (t − k_x − r)/2 and l0 = l1 − n_y/2.
  - For money: l0 = 10, l1 = 11.5. β = (−1, θ₁, θ₂), and the prior is truncated to
    θ₁ ∈ [0.5, 1.5], θ₂ ∈ [−12, 4].

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_w | money: W0, W1 (3×3), l0, l1 | Money CVAR.PRG:28-36; CVAR.OUT:3-12 | `sp.regress` residuals of Y and Z on X, then NumPy products | Mata | ✅ |
| ex9_1_mode | posterior mode θ = (0.8757, −3.2279), Hessian se (0.0848, 1.0660) | CVAR.PRG:60-90; CVAR.OUT:26-34 | no StatsPAI function — `scipy.optimize` on the kernel | Mata `optimize()` (`d2` evaluator, or numerical Hessian) | ✅ |
| ex9_1_joh | anchor: Johansen ML β for rank 1, unrestricted constant, 1 lagged difference | — | `sp.vec(d, ["m","y","r"], lags=1, rank=1, trend="c")` | `vec m y r, rank(1) lags(2) trend(constant)` | ✅ (normalise β to the m coefficient = −1) |
| ex9_1_post | Table 9.1 (truncated flat prior): posterior means and sds of θ = (0.9407, 0.1697; −3.868, 2.168), and their correlation −0.789 | Cres.prg; Cres.out:30-41 | hand-coded 2-D quadrature on the truncation box (fine grid) | Mata, the same grid | ✅ NumPy = Mata; book within its MC error (10,000 griddy-Gibbs draws) |
| ex9_1_alpha | Table 9.2: posterior moments of α (adjustment coefficients) | Cres.prg:138-180; Cres.out | hand-coded: E(α\|β) and Var(α\|β) integrated over the θ grid | Mata | ✅ |
| ex9_1_brp | Table 9.1 poly-t 1-1 and 2-1 columns (BRP) | Bmbook.dat; Bmbook.out:395-700 | no StatsPAI function | none (BRP is a DOS executable) | ⛔ (cite the values; the 1-1 flat-prior column should agree with ex9_1_post) |
| ex9_2_w | imports: W0, W1 (5×5) | Imports CVAR.PRG:41-52 | NumPy | Mata | ✅ |
| ex9_2_mode | posterior mode of the 6 free θ (rank 2; normalisation as in `beta = {...}`, line 58) | Imports CVAR.PRG:58-100; CRES.OUT:59-80 | `scipy.optimize` (hand-coded) | Mata `optimize()` | ✅ |
| ex9_2_joh | anchor: Johansen ML, rank 2, 3 lagged differences, **without** seasonal dummies | — | `sp.vec(d, [...5 vars], lags=3, rank=2)` | `vec ..., rank(2) lags(4)` | ✅ (this is not the book's model: `sp.vec` has no exogenous/seasonal terms) |
| ex9_2_joh_seas | Johansen with seasonal dummies q1–q3 | — | no StatsPAI option | `vec ..., rank(2) lags(4) sindicators(q1 q2 q3)` | ⛔ (gap) |
| ex9_2_post | Tables 9.3/9.4: griddy-Gibbs posterior moments of β and α | Imports CVAR.PRG:100-310; CRES.PRG; CRES.OUT:100-140 | hand-coded NumPy griddy-Gibbs (6-D, so quadrature is too costly) | Mata griddy-Gibbs, or Stata reads the NumPy draws | 🎲 |

## Book-specific pitfalls

- **Missing files.**
  - `CVAR.PRG` (Ch 9 money) saves `TIRA1.FMT`, `TESC1.FMT`, `TVAC1.FMT` and `MARG1.FMT`,
    which `Cres.prg` reads. They are not in the zip, so the Python port has to rebuild
    them.
  - The Imports programs load `DATA.FMT`; `read("imports")` gives the same 81×8 matrix,
    columns im, pdo, yy, exr, pmu, q1, q2, q3.
- **Presample in Stata `arch`.** Stata starts the ARCH recursion with ε² = mean(ε²) in the
  presample. The GAUSS likelihoods drop the first p observations. Use `ml model lf` with a
  hand-written evaluator, `if _n > 3`, to get the book's numbers. `sp.garch(presample="stata")`
  matches Stata's `arch`, not GAUSS.
- **Squared parameterisation.** GGARCH's `maxlik` estimates (√ω, √α, ρ, δ), since
  `lfgarch` squares b[1] and b[2]. The "natural" values in the OUT files are the squares,
  and their se's come from the delta method. Report the natural values.
- **The GGARCHS Student density has scale ν·h_t, not variance h_t** (GGARCHS.prg:285-287).
  - The MLE ν = 1.78 is below 2, so the variance is infinite.
  - Stata `arch, distribution(t)` and `sp.garch(dist="t")` use a standardised t, which
    needs ν > 2. Neither can reproduce 7.64.
- **ARCHTEST "Pxtt" uses X'X, not (X'X)⁻¹.** ARCHTEST.g:21-24 computes `xt[i,.]*mx*xt[i,.]'`
  with mx = X'X, so it is not the leverage. Copy it as written, then standardise it
  (line 29).
- **Kurtosis.** The programs print 3·mean(y⁴)/mean(y²)², which is three times the usual
  ratio. Copy it and label it as such.
- **Scaling.** Every Ch 7 posterior is for the series divided by 0.05576. The ARCHA,
  GGARCH and ARCHTEST programs also divide the level `rate` by the same constant.
- **Grids.** Simpson weights (1, 4, 2, …, 4, 1)·h/3 on 33 points: copy GAUSS `simp2` (ARCH.prg
  lines 80-130) exactly, including the grid bounds printed in the OUT files. The trapezoid
  rule in CDAH.G uses weights (½, 1, …, 1, ½).
- **Seeds.** GAUSS `rndseed`, `rndu` and `rndn` streams cannot be reproduced. The 🎲 examples
  draw in NumPy with a fixed seed, and Stata summarises the same draws from CSV.
- **Data dates.** The money data years and the import data quarters are not documented (see
  the README). The scripts use row indices, not dates.
- **`france_consumption` has 12 missing `rd` values** (code −9999.99 → NaN) at the start.

## StatsPAI gaps found while planning

- Bayesian regression with heteroskedasticity of known form (variance ∝ z^γ, with γ
  integrated out): no StatsPAI function.
- ARCH/GARCH with linear constraints across lag coefficients (fixed-weight ARCH): `sp.garch`
  has no `constraints`.
- ARCH/GARCH likelihood conditional on the first p observations (no presample fill):
  `sp.garch` has only the `presample` options "stata" and "rugarch".
- Student-t GARCH with the non-standardised (scale) parameterisation, allowing ν ≤ 2: not
  available.
- Bayesian ARCH/GARCH posterior (quadrature or MCMC): no StatsPAI function.
- Bayesian cointegration posterior for β (Bauwens–Lubrano kernel), and griddy-Gibbs in
  general: no StatsPAI function.
- `sp.vec` / `sp.johansen` have no exogenous regressors or seasonal dummies (Stata `vec,
  sindicators()`).
- A generic 1-D/2-D quadrature helper for posterior moments would remove most of the
  hand-coding in this book (`sp.mcmc` has none).

## Suggested order

1. ch07_arch.py, ex7_3_desc, ex7_7_ols and ex7_7 (S): plain OLS and an F test against
   ARCHTEST.OUT.
2. ch07_heteroskedasticity.py (S): WLS, then the 66-point trapezoid; check against
   CDAWD.OUT.
3. ch07_arch.py, the quadratures ex7_3_post and ex7_4_archa (M), then ex7_5_post (4-D, M).
   The Stata `ml` references for ex7_3_mle, ex7_5_mle and ex7_6_mle go into the do-file,
   even though no sp side exists.
4. ch09_cointegration.py, money (M): W matrices, mode and quadrature. Then imports (L):
   6-D griddy-Gibbs, and the CRES.OUT layout to decode.
5. ch08_data.py (S).
