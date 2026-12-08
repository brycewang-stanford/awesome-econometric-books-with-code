# Porting plan: Khandker, Koolwal and Samad, *Handbook on Impact Evaluation*

Status (2026-12-08): **code ready, waiting for data.** The port covers the Stata exercises of
Part 2 (randomization, propensity score matching, double difference, instrumental variables,
regression discontinuity) on the Bangladesh microcredit household survey. The five chapter
scripts (`ch12_randomization.py` … `ch16_regression_discontinuity.py`, 86 results) and the
Stata 18 reference do-files (`stata/ch12.do` … `stata/ch16.do`) are written. They have been run
end to end on synthetic data with the same variable names, types and ranges, kept outside the
repository and since deleted. `tools/compare.py` lined up every id and term (84 ✅, 1 ⚠️ from
`attnd`'s float rounding, 1 ❌ from a flat likelihood direction of `etregress` that only the
synthetic data have). No `parity/stata_results/` is committed. What is left needs the data: run
the scripts, the do-files and `tools/compare.py` (exact steps in [`README.md`](README.md)), build
the notebooks, and update the Chinese problems file with the real numbers.

**Decision (2026-12-08):** wait until the user has put the three data files in `~/.cache/hie-data`; do not mirror or commit them. The book is in wave 3.

Decisions taken in the port:
- CI: every chapter script calls `hiefit.need(...)` first. Without the data it prints the
  download steps and raises `SystemExit(0)`. `tools/compare.py` runs the scripts with `runpy`,
  so for this book it ends with status 0 and writes no report, and committed results cannot
  turn CI red. A cleaner alternative (a `PARITY_SKIP` convention in `tools/compare.py`) needs
  a change to the shared tool.
- Weighted `pscore` (gap 1): the score is the weighted `sp.probit` prediction, which is the
  book's. `attnd`/`attr`/`attk` and the PSM-DD use only the score and its common support, so
  they reproduce the book. The blocks and `atts` are compared on the unweighted score, and the
  Stata reference runs both.
- `nnmatch` (gap 4) is compared without weights. `dmexogxt` (gap 5) is not run.
- Bootstrap SEs (`attk` 50 reps, RD 100 reps) use NumPy resamples (seeds 436; 12345, 12345,
  123) written to `$HIE_CACHE/csv/`. Stata reads the same resamples, so the SEs are compared
  exactly and none is 🎲.
- `ivreg` → `ivregress 2sls, small` (the old command's small-sample SEs); `ex15_3_f` keeps the
  book's male instruments, and `ex15_3_f_fch` uses the female ones.

**Read first: the data are not downloadable by script.** The World Bank Microdata Library
(study 436) asks every user to accept its terms of use before the download, and the files may not
be redistributed. `hie_data.py` downloads nothing. Before any work, put `hh_91.dta`, `hh_98.dta`
and `hh_9198.dta` into `~/.cache/hie-data` by hand (steps in [`README.md`](README.md)). Do not
commit the data, CSV copies of it, or parity CSVs that list individual observations. Parity CSVs
of estimates (coefficients, SEs, N) are fine.

Consequence for CI: `.github/workflows/parity.yml` runs `tools/compare.py` on every book that has
`parity/stata_results/`, and CI cannot get these files. Before committing `stata_results/`, make
the chapter scripts skip cleanly when `hie_data.missing()` is non-empty, or keep this book out of
CI (ask the user which). Do not let this book turn CI red.

## Scope

- Book's code: 5 Stata do-files in `original/` (431 lines in all), one per exercise chapter of
  Part 2. No R or Python. The do-files are written for Stata 8–10 (`#delimit ;`, `set mem`,
  `for var ...:`, `ivreg`, `treatreg`, `locpoly`, old `bootstrap "cmd" exp` syntax, `merge` without
  `1:1`). The Stata reference do-files must use Stata 18 syntax (see the table) and say so.
- Data module: `hie_data.py` (`read("hh_91")`, `read("hh_98")`, `read("hh_9198")`).
- Planned scripts: 5 chapter scripts, about 60 examples, of which about 50 can be checked
  against Stata; 5 bootstrap standard errors are 🎲.
- Book chapter numbers: Part 2 of the book is chapters 11–17 (11 introduces Stata, 12–16 are the
  exercises below, 17 holds the answers). Check the numbering against the World Bank PDF
  (<https://doi.org/10.1596/978-0-8213-8028-4>) before naming the scripts; the plan below
  assumes 12–16.
- Out of scope: chapter 11 (Stata basics, no estimates); the chapter questions of Part 2 (answers
  only, no code).

## Variables the do-files build (all chapters)

- `lexptot = ln(1 + exptot)` (per-capita household expenditure), `lnland = ln(1 + hhland/100)`.
- `vill = thanaid*10 + villid`.
- Programme dummies: `dmmfd` (male member participates), `dfmfd` (female member participates).
- Controls, always in this order: `sexhead agehead educhead lnland vaccess pcirr rice wheat milk
  oil egg`. Keep the order in the Python formulas (compare.py matches by position when names
  differ).
- Variable ranges such as `agehead-educhead` and `rice-oil` (in `iv.do`) depend on the column
  order of the `.dta` file. Read the order from the file (`list(read("hh_98").columns)`) and
  write the names out in both Stata and Python; do not keep the ranges in the Stata reference.
- `weight` is a sampling weight: `[pw=weight]` → `weights="weight"` with robust SEs (Stata makes
  `pweight` regressions robust automatically). Check what `sp.regress(..., weights=...)` does
  for SEs and pass `robust="hc1"` explicitly.

## Chapter plan

### ch12_randomization.py — Randomized impact evaluation

Original code: [`original/random.do`](original/random.do) (69 lines). Data: `read("hh_98")`
(1998/99 round); `progvillm = max(dmmfd) by vill`, `progvillf = max(dfmfd) by vill` (programme
placement at village level).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_1_m, ex12_1_f | t test of `lexptot` by `progvillm` / `progvillf` | random.do:18-19 | `sp.ttest(d, "lexptot", by="progvillm")` | `ttest lexptot, by(progvillm)` | ✅ (export `r(t)`, `r(mu_1)`, `r(mu_2)`) |
| ex12_2_m, ex12_2_f | OLS `lexptot` on placement | 22-23 | `sp.regress("lexptot ~ progvillm", d)` | `regress lexptot progvillm` | ✅ |
| ex12_3_m, ex12_3_f | same + 11 controls, `[pw=weight]` | 26-29 | `sp.regress(..., weights="weight", robust="hc1")` | `regress ... [pw=weight]` | ✅ |
| ex12_4_m, ex12_4_f | t test by participation `dmmfd` / `dfmfd` | 33-34 | `sp.ttest` | `ttest lexptot, by(dmmfd)` | ✅ |
| ex12_5_m, ex12_5_f | OLS on participation | 37-38 | `sp.regress` | `regress` | ✅ |
| ex12_6_m, ex12_6_f | participation + controls, pw | 41-44 | `sp.regress` weighted | `regress [pw]` | ✅ |
| ex12_7_m, ex12_7_f | participation + placement + controls, pw | 47-50 | `sp.regress` weighted | `regress [pw]` | ✅ |
| ex12_8_m, ex12_8_f | participation within programme villages, no controls, pw | 53-54 | `sp.regress` on `d[d.progvillm == 1]` | `regress ... if progvillm==1 [pw]` | ✅ |
| ex12_9_m, ex12_9_f | same with controls | 55-58 | idem | idem | ✅ |
| ex12_10_m, ex12_10_f | spillover: placement among non-participants, pw | 61-62 | `sp.regress` on `dmmfd == 0` | `regress ... if dmmfd==0 [pw]` | ✅ |
| ex12_11_m, ex12_11_f | spillover with controls | 64-67 | idem | idem | ✅ |

About 22 checkable results. Effort S.

### ch13_psm.py — Propensity score matching

Original code: [`original/psm.do`](original/psm.do) (60 lines). Data: `read("hh_98")`.

The do-file uses Becker and Ichino's `pscore`, `attnd`, `atts`, `attr`, `attk` (Stata Journal
st0026) and Abadie et al.'s `nnmatch` (st0072). **None of them is installed** in the local Stata
(`~/Library/Application Support/Stata/ado/plus/`): install them from the Stata Journal archive
(`net search st0026`, `net search nnmatch`) for the reference run, or use the built-in
equivalents where they exist and say which. `psmatch2` and `pstest` are installed.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_1_m | pscore (probit) of `dmmfd` on 11 controls, `[pw=weight]`, `comsup level(0.001)`, blocks | psm.do:17-18 | `sp.pscore(d, "dmmfd", controls, ps_model="probit", common_support=True, level=0.001)` | `pscore ... , pscore(ps98) blockid(blockf1) comsup level(0.001)` | ⛔ until `sp.pscore` takes weights (gap 1); unweighted variant ✅ |
| ex13_2_m | pscore without `lnland` and `egg` (the specification used for matching) | 20-21 | idem | idem | same as above |
| ex13_3_m | nearest-neighbour ATT (`attnd`, comsup, pweights) | 24 | `sp.psmatch2(d, treat="dmmfd", outcome="lexptot", pscore="ps98", common_support="treated", ties=True)` | `attnd lexptot dmmfd [pw=weight], pscore(ps98) comsup` | ✅ for the ATT (weights: check whether attnd uses them; gap 2) |
| ex13_4_m | stratification ATT (`atts`) on the pscore blocks | 27 | `sp.match(d, y="lexptot", treat="dmmfd", method="stratify", strata="blockf1", ...)` — verify that it reproduces `atts` exactly | `atts lexptot dmmfd, pscore(ps98) blockid(blockf1) comsup` | ✅ if `strata=` gives atts' weighting, else gap 3 |
| ex13_5_m | radius ATT, radius 0.001 (`attr`) | 31 | `sp.psmatch2(..., method="radius", caliper=0.001, radius_weights="pairs")` | `attr lexptot dmmfd, pscore(ps98) radius(0.001) comsup` | ✅ (ATT and attr's SE) |
| ex13_6_m | kernel ATT, bootstrap SE (50 reps) | 35 | `sp.psmatch2(..., method="kernel", kernel="normal", bwidth=0.06)` | `attk lexptot dmmfd, pscore(ps98) comsup bootstrap reps(50)` | ATT ✅; SE 🎲 (`PARITY_MC`) |
| ex13_1_f ... ex13_6_f | the same five steps for `dfmfd` | 41-55 | idem | idem | idem |
| ex13_7_m, ex13_7_f | covariate nearest-neighbour matching, ATT, 1 match, pweights | 58-59 | `sp.match(d, y="lexptot", treat="dmmfd", covariates=controls, method="nnmatch", estimand="ATT", n_matches=1)` | `nnmatch lexptot dmmfd ... [pw=weight], tc(att) m(1)` or `teffects nnmatch (lexptot controls) (dmmfd), atet nneighbor(1)` | ✅ unweighted; weighted ⛔ (gap 4) |

About 26 results, 2 🎲. Effort M (the Becker–Ichino commands and their weight handling need
care).

Notes:
- `attk` defaults: Gaussian kernel, bandwidth 0.06 (see StatsPAI's own translation notes in
  `~/Documents/GitHub/StatsPAI/src/statspai/agent/_translation/_stata_matching.py`).
- `pscore` and `attnd` fit a **probit** unless `logit` is given: `ps_model="probit"`.
- `attnd` breaks ties at random and keeps all tied controls; set `ties=True` and check that the
  data have no exact ties in `ps98`, else the Stata number depends on the seed.

### ch14_double_difference.py — Double-difference (DD)

Original code: [`original/dd.do`](original/dd.do) (145 lines). Data: `read("hh_9198")` (panel,
`nh` household id, `year` 0 = 1991/92, 1 = 1998/99) and `read("hh_91")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_1_m, ex14_1_f | t test of the 1998–1991 change in `lexptot` by participation | dd.do:11-20 | `sp.ttest` on the wide difference | `ttest lexptot9891, by(dmmfd)` | ✅ |
| ex14_2_m, ex14_2_f | DD regression `lexptot ~ year + dmmfd98 + dmmfdyr` | 23-35 | `sp.regress` | `regress` | ✅ |
| ex14_3_m, ex14_3_f | same + controls, pw | 38-39 | `sp.regress` weighted | `regress [pw]` | ✅ |
| ex14_4_m, ex14_4_f | household FE, basic | 42-43 | `sp.panel(d, "lexptot ~ year + dmmfd98 + dmmfdyr", entity="nh", time="year", method="fe")` | `xtreg ..., fe i(nh)` | ✅ (note: `dmmfd98` is time-invariant and drops out) |
| ex14_5_m, ex14_5_f | household FE with controls | 46-47 | idem | `xtreg ..., fe i(nh)` | ✅ |
| ex14_6 | `sum target if progvill==1` | 58 | `d.loc[...].mean()` | `summarize`, `psc` of `r(mean)` | ✅ |
| ex14_7, ex14_8 | cross-section DD on `hh_91`: `progvill target progtarget`, without / with controls (pw) | 60-61 | `sp.regress` | `regress` | ✅ |
| ex14_9, ex14_10 | same with village FE | 62-63 | `sp.panel(..., entity="vill", method="fe")` | `xtreg ..., fe i(vill)` | ✅ (`progvill` is village-level and drops out) |
| ex14_11_m, ex14_11_f | first-differenced regression with initial conditions, pw | 66-99 | `sp.regress` on the differenced frame | `regress ... if year==0 [pw]` | ✅ |
| ex14_12_m, ex14_12_f | PSM-restricted sample (pscore blocks on baseline), then household FE | 101-143 | `sp.pscore` (unweighted until gap 1) → filter → `sp.panel` | `pscore [pw]` → `xtreg, fe` | ⚠️ depends on gap 1 (the weighted pscore decides which households stay) |

About 22 results. Effort M.

Notes:
- `by nh: gen dlexptot = lexptot[2] - lexptot[1]` after `sort nh year`: the difference is stored
  on **both** rows of the household; the regression keeps `year == 0` rows. Reproduce exactly.
- The PSM-DD blocks use the old `merge nh using` (1:1 on `nh`); in Stata 18 write
  `merge 1:m nh using ...`.

### ch15_instrumental_variables.py — Instrumental variables

Original code: [`original/iv.do`](original/iv.do) (81 lines). Data: `read("hh_98")`,
`read("hh_9198")`. Instruments: `mchoice = (village has a male programme) & (hhland < 50)`
interacted with each exogenous control (`mchX`); the same with `fchoice` for women.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex15_1_m | 2SLS of `lexptot` on `dmmfd`, instruments = controls × `mchoice` | iv.do:22-23 | `sp.ivreg("lexptot ~ (dmmfd ~ mchagehead + ...) + agehead + ...", d)` (formula `"y ~ (endog ~ z1 + z2) + exog"`) | `ivregress 2sls lexptot controls (dmmfd = mch*)` (the book's `ivreg`) | ✅ |
| ex15_1_m_endog | endogeneity test (`ivendog`: Durbin–Wu–Hausman) | 25 | `sp.estat(res, "endogenous")` (Durbin and Wu–Hausman) | `estat endogenous` after `ivregress` (built-in; `ivendog` is SSC and not installed) | ✅ |
| ex15_1_f (+ _endog, + first stage) | same for `dfmfd`, with `first` | 28-31 | idem | idem | ✅ |
| ex15_2_m, ex15_2_f | endogenous treatment (`treatreg`) by ML | 34-37 | `sp.etregress(d, y="lexptot", x=controls, treatment="dmmfd", z=controls + mch_vars, method="mle")` | `etregress lexptot controls, treat(dmmfd = controls mch*)` (the book's `treatreg`) | ✅ (ML: compare coefficients and SEs; also ρ, σ, λ) |
| ex15_3_m, ex15_3_f | IV with village FE in the 1998 cross-section | 40-57 | `sp.xtivreg(d, y="lexptot", x=[...], endog="dmmfd", instruments=[...], id="vill", method="fe")` | `xtivreg ..., fe i(vill)` | ✅ |
| ex15_3_m_endog | `dmexogxt` (Davidson–MacKinnon exogeneity test for panel IV) | 53, 57 | no StatsPAI function (gap 5) | `dmexogxt` (SSC, not installed) | ⛔ unless gap 5 is closed |
| ex15_4_m, ex15_4_f | IV with household FE, panel 1991–98 | 60-79 | `sp.xtivreg(..., id="nh", method="fe")` | `xtivreg ..., fe i(nh)` | ✅ |

About 14 results. Effort M.

Notes:
- `ex15_3_f` (line 54-55) instruments `dfmfd` with the **male** instruments `mch*` — almost
  certainly a slip in the original. Reproduce it as written (that is the book's number) and say
  so in a markdown cell; optionally add `ex15_3_f_fch` with `fch*`.
- Lines 44 and 47 group by `vill year` in `hh_98`; check that `hh_98` has a `year` column (if it
  does not, Stata stops there — then the original never ran as printed; document it).
- The constant and `year`: in the 1998 cross-section `year` is constant and is dropped.

### ch16_regression_discontinuity.py — Regression discontinuity

Original code: [`original/rd.do`](original/rd.do) (76 lines). Data: `read("hh_98")`. Cut-off:
eligibility `hhland < 50` decimals; running variable `lnland`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex16_1 | sharp RD: local linear fits (`locpoly`, triangle kernel, bandwidth 3, degree 1) on each side, evaluated at every `lnland`; difference of the mean fits in `[45, 50)` and `[50, 55)` | rd.do:15-29 | `sp.lpoly(d_left, "lexptot", "lnland", bandwidth=3, degree=1, kernel="triangular", grid=d.lnland.values)` on each side | `lpoly lexptot lnland if hhland<50, at(lnland) kernel(triangle) bwidth(3) degree(1) generate(...) nograph` (built-in `lpoly` replaces `locpoly`) | ✅ for the point estimate |
| ex16_1_se | bootstrap SE (100 reps, seed 12345) and t | 32-35 | `sp.bootstrap(d, statistic=..., n_boot=100)` | `bootstrap r(diff_outcome), reps(100) seed(12345): rd_sharp lexptot` | 🎲 (`PARITY_MC`) |
| ex16_2_m, ex16_2_f | fuzzy RD: ratio of the outcome jump to the participation jump, means over `[45, 55]` | 41-63 | two `sp.lpoly` fits per variable | `lpoly` as above | ✅ |
| ex16_2_m_se, ex16_2_f_se | bootstrap SEs (100 reps, seeds 12345 and 123) | 65-74 | `sp.bootstrap` | `bootstrap` | 🎲 |

5 results, 3 🎲. Effort S–M.

Notes:
- `locpoly` (the old user-written command) and `lpoly` must give the same fit for the same kernel,
  bandwidth and degree; confirm once with `locpoly` installed (`net search locpoly`) if anything
  differs. The Python grid is the observed `lnland` values on the opposite side (`at(lnland)`
  evaluates at every observation, including those across the cut-off).
- The sharp design first **drops** households whose participation contradicts the rule (line 15);
  the fuzzy design does not.
- `sp.rdrobust` is the modern estimator, not what the book computes; add it only as an extra cell
  (`ex16_3_rdrobust`, checkable against `rdrobust`, which is installed).

## Book-specific pitfalls

- The data are behind a terms page: no data in the repo, no per-observation output in parity
  files, CI skip (see the top).
- `[pw=weight]`: Stata's `regress` with pweights reports HC1-type robust SEs; `xtreg, fe` in the
  do-files is unweighted. Do not add weights where the book has none.
- Old syntax to modernise in the Stata reference: `treatreg` → `etregress`, `ivreg` →
  `ivregress 2sls`, `locpoly` → `lpoly`, `bootstrap "cmd" exp` → `bootstrap exp: cmd`,
  `merge nh using` → `merge 1:m`, `for var a-b: gen mchX = ...` → `foreach`.
- `pscore`, `attnd`, `atts`, `attr`, `attk`, `nnmatch`, `ivendog`, `dmexogxt` are not installed
  locally; `psmatch2`, `pstest`, `rdrobust` are.
- Bootstrap and kernel-matching SEs are random: draw the bootstrap indices once in Python (fixed
  seed), save them to CSV in the cache, and let Stata read them if exact SEs are wanted;
  otherwise mark them 🎲 with `PARITY_MC`.

## StatsPAI gaps found while planning

1. `sp.pscore` has no `weights` argument; Stata `pscore ... [pw=weight]` weights the probit.
2. `sp.psmatch2` has no sampling-weight argument (`attnd ... [pweight=weight]`).
3. No direct equivalent of Becker–Ichino `atts` (stratification ATT on the `pscore` blocks);
   check whether `sp.match(method="stratify", strata=<block column>)` reproduces it before
   reporting.
4. `sp.match(method="nnmatch")` / `statspai.matching.nnmatch.nnmatch` have no weights
   (`nnmatch ... [pw=weight]`).
5. No Davidson–MacKinnon exogeneity test for FE-IV (`dmexogxt`) after `sp.xtivreg`.

## Suggested order

1. ch12 (S): plain and weighted OLS, t tests — sets up the data handling and the CI skip.
2. ch14 (M): OLS, FE; leave `ex14_12_*` until gap 1 is settled.
3. ch15 (M): 2SLS, `etregress`, `xtivreg`.
4. ch16 (S–M): `lpoly` fits; bootstrap last.
5. ch13 (M): install st0026/nnmatch in Stata first; weighted variants depend on gaps 1, 2, 4.
