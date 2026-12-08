# Porting plan: Bogetoft and Otto, *Benchmarking with DEA, SFA, and R*

Status: **done** (2026-12-08): 11 results, 10 ✅ · 1 ❌ (`ex7_2_milk`, StatsPAI Hessian step), see
[`parity/PARITY.md`](parity/PARITY.md). SFA only, as decided below; ex7_1 also exports the LR test
and log likelihood (`ex7_1_sigma`); the optional milkProd fit is done; an extra cost frontier on
`pigdata` (`ex7_3_pigcost`, not from the help pages) was added. Plan as written before the port:

The book teaches efficiency measurement by data envelopment analysis (DEA)
and stochastic frontier analysis (SFA) with the authors' R package Benchmarking. StatsPAI has SFA
(`sp.frontier`) but no DEA, so the checkable port is the SFA part; the DEA examples, most of the
book, can only be documented unless a decision is taken to add an unchecked or Mata-checked DEA
(see "Decision needed" below).

**Decision (2026-12-08):** port the SFA part only. Every DEA and StoNED example goes under "Not covered" in the chapter scripts and into the StatsPAI problem report as a missing feature; do not implement DEA in this folder.

## Scope

- Book's code: no book scripts exist. The worked examples are the `\examples` sections of the
  Benchmarking 0.33 help pages in [`original/man/*.Rd`](original/man/) (32 files; `\examples`
  starts near the end of each file). The Rd files cite the book's chapters only for SFA
  (`sfa.Rd:190`: chapters 7 and 8; `eff.Rd:57`, `sfa.Rd:213`: Eq. (7.21), p. 219), mergers
  (`dea.merge.Rd:73`: chapter 9) and `mea` (`mea.Rd:84`: pp. 121–124). **The chapter numbers used
  below for the DEA examples (4, 5, 6, 11) are provisional**; no copy of the book is available
  here. Rename the ids if the book's numbering differs.
- Data module: [`dea_data.py`](dea_data.py): `read("charnes1981")` (70 × 11), `read("milkProd")`
  (108 × 5), `read("norWood2004")` (113 × 7), `read("pigdata")` (248 × 19), `read("projekt")`
  (101 × 14). Most Rd examples use small matrices typed into the code, not these data sets.
- Planned scripts: **1 required** (`ch07_sfa.py`), about 7 example ids, 6 checkable against Stata
  (✅), 1 ⛔ on the StatsPAI side. About 20 DEA examples are ⛔ (no StatsPAI function, no
  installed Stata command); with the optional DEA route below they become 4 more scripts.
- Out of scope, with reasons:
  - Plotting functions (`dea.plot`, `dea.plot.frontier`, `dea.plot.isoquant`, `eff.dens`,
    `mea.lines`), and the `critValue`/`typeIerror` examples on `rnorm` draws (`critValue.Rd`,
    `typeIerror.Rd`: quantiles of simulated numbers, nothing estimated).
  - `outlier.ap` (`outlier.Rd`): data-cloud outlier detection on `rnorm` data, no StatsPAI or
    Stata counterpart.
  - Numbers typed into the book's text that are not in the package (README "Gaps").

## Decision needed (DEA)

DEA is a linear program per firm. StatsPAI has **no DEA function** (checked on 1.47.0 and the
main branch: no `dea`, `sdea`, `stoned`, `cnls`; `sp.malmquist` is an SFA-based Malmquist index,
not Benchmarking's DEA Malmquist). On the Stata side, `which dea`, `which teradial` and
`which tenonradial` find nothing on this machine; user-written DEA commands exist (Ji and Lee's
`dea` in the Stata Journal, Badunenko and Mozharovskyi's `teradial`/`tenonradial`), and Mata's
`LinearProgram()` (built in, works in Stata 18) can solve the same programs.

Options for the porting agent, to confirm with the user before starting:

1. **Document only (default).** List every DEA example under "Not covered" in the README with the
   reason, file the DEA gap in the Chinese StatsPAI report, port SFA only. Effort S.
2. **Plain SciPy DEA, checked against Mata.** Compute the DEA programs with
   `scipy.optimize.linprog` in a book-local `deafit.py`, clearly labelled "not StatsPAI", and
   compute the same programs in Stata with Mata `LinearProgram()` (or an installed `teradial`).
   This checks the arithmetic, not StatsPAI; mark the rows "no StatsPAI function" in PARITY.md.
   Effort L (input/output orientation, CRS/VRS/DRS/IRS/FDH, slacks, super-efficiency, directional
   and dual models).

Do not present option 2 as a StatsPAI replication.

## Chapter plan

### ch07_sfa.py — stochastic frontier analysis (Chapters 7–8)

Original code: `original/man/sfa.Rd` examples (lines 242-269), `original/man/eff.Rd`.
Data: the example simulates its data with `rnorm` (n = 50): `x1 = 1:50 + N(0,10)`,
`x2 = 100 + N(0,10)`, `y = 0.5 + 1.5 x1 + 2 x2 + N(0,1) − max(0, N(0,1))` (`sfa.Rd:248-252`).
**Draw these once in Python with a fixed seed, write them to `<cache>/csv/sfa_sim.csv`, and let
Stata read the file.** R's draws cannot be reproduced, so the help page's printed numbers will
differ; say so in the first markdown cell.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_coef | normal–half-normal production frontier, linear in x1, x2: β and SEs | sfa.Rd:253-254 | `sp.frontier(d, "y", ["x1","x2"], dist="half-normal", vce="oim")` | `frontier y x1 x2, distribution(hnormal)` | ✅ |
| ex7_1_sigma | σ² = σ_u² + σ_v² and λ = σ_u/σ_v (`sigma2.sfa`, `lambda.sfa`) | sfa.Rd:267-268 | from `res.params["ln_sigma_u"]`, `["ln_sigma_v"]` (ln σ, not ln σ²) | `e(sigma_u)`, `e(sigma_v)`; `_diparm` sigma2, lambda | ✅ |
| ex7_1_te | efficiency E[exp(−u) \| ε] (Battese–Coelli; `eff(o)`, `te.sfa`) | sfa.Rd:258-261 | `res.efficiency(method="bc")` | `predict te, te` | ✅ (all 50) |
| ex7_1_teJ | exp(−E[u \| ε]) (JLMS; `teJ.sfa`) | sfa.Rd:263 | `res.efficiency("jlms")` (= `np.exp(-res.inefficiency())`, checked) | `predict u, u` → `exp(-u)` | ✅ |
| ex7_1_teMode | exp(−M[u \| ε]) (conditional mode; `teMode.sfa`) | sfa.Rd:262, 264 | no StatsPAI function (only `"bc"`, `"jlms"`) | `predict m, m` → `exp(-m)` | ⛔ StatsPAI side (Stata ✅); optional NumPy formula with a note |
| ex7_2_milk | log Cobb–Douglas frontier of milk on energy, vet, cows (data set example setup, `milkProd.Rd`); coefficients, σ_u, σ_v | milkProd.Rd examples | `sp.frontier(d, "lmilk", ["lenergy","lvet","lcows"])` | `frontier lmilk lenergy lvet lcows` | ✅ (optional: the Rd example only builds x and y; the log specification is the porting agent's choice — say so) |
| ex7_2_milk_te | Battese–Coelli efficiencies of the 108 farms | — | `res.efficiency()` | `predict te, te` | ✅ (optional, with ex7_2_milk) |

Not covered in this script (list them in its "Not covered" cell):

- **ex8_1_stoned** — StoNED (convex nonparametric least squares + method of moments or
  pseudo-likelihood), `stoned.Rd:94-104` on `runif`/`rnorm` data: no StatsPAI function, no Stata
  command checked. ⛔
- `sfa.cost` (`sfa.Rd:38`): no example in the Rd file. `sp.frontier(cost=True)` and Stata
  `frontier ..., cost` exist; if the porting agent wants a cost-frontier example, use
  `read("pigdata")` (it has costs and prices) and label it as not from the original code.

### DEA examples (⛔ unless option 2 is chosen)

Each row: Benchmarking function, Rd lines, and what option 2 would need. Stata reference under
option 2 = Mata `LinearProgram()` (or `teradial` after `net install`), never a StatsPAI number.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_dea | input-oriented VRS efficiency, 7 firms, 1 input, 1 output; `eff`, `lambda`, `(1−eff)·x` | dea.Rd:350-360 | no StatsPAI function | none installed | ⛔ |
| ex4_1_slack | slacks after the radial step (`SLACK=TRUE`) | dea.Rd:362-364, slack.Rd | no StatsPAI function | none installed | ⛔ |
| ex4_1_fdhplus | FDH+ technology with `param=c(.7,1.2)` | dea.Rd:369 | no StatsPAI function | none | ⛔ |
| ex4_2_pkg | VRS input efficiency, peers, λ for firms A–D; super-efficiency | Benchmarking-package.Rd examples | no StatsPAI function | none installed | ⛔ |
| ex4_3_peers | peers, number of peers | peers.Rd | no StatsPAI function | none | ⛔ |
| ex4_4_excess | excess inputs/outputs, input and graph orientation | excess.Rd | no StatsPAI function | none | ⛔ |
| ex4_5_charnes | VRS efficiency of 70 school sites (5 inputs, 3 outputs), sites that are peers for > 20 units | charnes1981.Rd | no StatsPAI function | none installed | ⛔ |
| ex4_6_eladder | efficiency ladder for Tacoma (CRS) | eladder.Rd | no StatsPAI function | none | ⛔ |
| ex5_1_sdea | super-efficiency | sdea.Rd | no StatsPAI function | none installed | ⛔ |
| ex5_2_dual | dual DEA (CRS) and weight restrictions | dea.dual.Rd | no StatsPAI function | none | ⛔ |
| ex5_3_direct | directional efficiency for three directions | dea.direct.Rd | no StatsPAI function | none | ⛔ |
| ex5_4_mea | multi-directional efficiency analysis (pp. 121–124) | mea.Rd | no StatsPAI function | none | ⛔ |
| ex5_5_add | additive model slacks (VRS) | addModel.Rd | no StatsPAI function | none | ⛔ |
| ex5_6_costopt | cost efficiency, technical and allocative efficiency (`cost.opt`, RTS = 1) | cost.opt.Rd | no StatsPAI function | none | ⛔ |
| ex6_1_boot | bootstrapped DEA (Simar–Wilson), bias-corrected efficiencies, scale test | dea.boot.Rd | no StatsPAI function | none installed | ⛔ (also random: would need exported draws) |
| ex9_1_merge | merger gains `dea.merge`, CRS and VRS (chapter 9) | dea.merge.Rd, make.merge.Rd | no StatsPAI function | none | ⛔ |
| ex11_1_malmq | DEA Malmquist index, 2 periods, VRS | malmq.Rd | no StatsPAI function (`sp.malmquist` is SFA-based) | none | ⛔ |
| ex11_2_malmquist | DEA Malmquist over 3 periods, technical change, efficiency change | malmquist.Rd | no StatsPAI function | none | ⛔ |

## Book-specific pitfalls

- **Benchmarking's `sfa` is linear in the variables it is given.** The help-page example fits
  `y` on `x1`, `x2` in levels, not logs, and still reports `exp(−u)`-type efficiencies. Do the
  same in StatsPAI and Stata (pass the level variables); do not take logs for ex7_1.
- **Parameterisation and SEs.** `sfa()` maximises over `par = c(beta, lambda)` with `ucminf` (σ² reported separately) and takes SEs
  from a numerical Hessian (`hessian=2`); Stata `frontier` maximises over `(β, lnσ_v², lnσ_u²)`
  and reports σ², λ via delta method; `sp.frontier` estimates `ln_sigma_u`, `ln_sigma_v` (ln σ, half of Stata's ln σ²). Point estimates agree at the optimum; SEs of σ² and λ are
  delta-method transforms in Stata and direct in R — compare StatsPAI with Stata only, with OIM on
  both sides (`vce="oim"`).
- **Efficiency definitions** (`sfa.Rd:211-223`): `te.sfa` = Battese–Coelli E[exp(−u)|ε]
  (Stata `predict, te`); `teJ.sfa` = exp(−E[u|ε]) (Stata `predict, u`); `teMode.sfa` =
  exp(−mode) (Stata `predict, m`). Name the definition in each markdown cell.
- **Simulated data.** Never try to reproduce R's `rnorm` draws; draw in Python, export, let Stata
  read the CSV. A one-sided term `max(0, N(0,1))` is a *half-normal with a point mass at 0*, not
  a half-normal: the help page's DGP is not exactly the model fitted. Keep it as in the original
  and say so.
- **Convergence.** With n = 50, the half-normal model can hit λ → 0 (wrong skewness of OLS
  residuals). Check the OLS residual skewness of the drawn sample is negative; if not, change the
  seed once and record it.
- **DEA orientation and returns to scale defaults.** Benchmarking's `dea()` defaults to
  `RTS="vrs"`, `ORIENTATION="in"` (`dea.Rd:19`); efficiencies are Farrell input efficiencies
  (≤ 1). Stata's `teradial` reports Farrell measures too, but check its orientation/RTS options
  if option 2 is chosen.
- `charnes1981` has a `name` column (Tacoma is used in `eladder.Rd`); read it as a categorical.

## StatsPAI gaps found while planning

- No DEA: radial efficiency (CRS/VRS/DRS/IRS/FDH/FDH+), slacks, peers and λ, super-efficiency,
  dual and weight-restricted DEA, directional distance functions, MEA, additive model.
- No cost/revenue/profit efficiency by DEA (`cost.opt`, allocative efficiency).
- No DEA bootstrap (Simar–Wilson) or DEA-based tests.
- No DEA Malmquist index (`sp.malmquist` is SFA-based; worth saying in its docstring).
- No merger analysis by DEA.
- No StoNED / CNLS.
- `sp.frontier`: no conditional-mode efficiency (Jondrow et al. mode; Stata `predict, m`).

## Suggested order

1. `ch07_sfa.py` (S): draw and export the simulated data, ex7_1_* against Stata `frontier`;
   optional ex7_2_milk.
2. Ask the user about the DEA decision. Under option 1, write the README's "Not covered" list from
   the DEA table above (S). Under option 2, `deafit.py` with SciPy and Mata `LinearProgram()`
   do-files, chapter scripts ch04, ch05, ch06, ch09/ch11 (L).
