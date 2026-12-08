# Porting plan: Baltagi, *Econometric Analysis of Panel Data* (6th ed., Springer, 2021)

Status: done (2026-12-08, StatsPAI 1.47.0): 89 compared, 69 ✅, 2 ⚠️,
18 ❌ (see `parity/PARITY.md` and the book's README). Where the port departs
from the plan below:

- `ex9_3` (`xtreg, sa` on the unbalanced hedonic panel) is not compared:
  `sp.panel` has no Swamy–Arora/Baltagi–Chang switch, only Stata's default
  `re` (`ex9_1_re`, ✅). It is listed under "Not covered".
- `ex11_3_q50` was dropped: `sp.panel_probit` in 1.47.0 has only plain
  quadrature (very slow at 50 points); `ex11_3` (adaptive, ❌ with a note)
  and `ex11_3_gh` (plain, ✅) show the difference, and StatsPAI main is
  adaptive.
- `ex10_1` uses `sp.poisson` with firm dummies (Stata's SEs exactly);
  `sp.fepois(vcov="iid")` is `ex10_1_fepois` (fixest's small-sample factor, ❌).
- `ex3_1_fe` keeps the year dummies (`C(year)`), `ex3_1_twoway` is
  `method="twoway"`.
- The rebuilt `productivity()` file and the Cameron–Trivedi patents file
  reproduce Negash's printed estimates (Tables 9.5–9.6 and 10.4).

## Scope

- **Book's code.** Baltagi published none. Solomon Negash's Stata log is
  `original/negash-stata/baltagi_panel_data_stata.txt` (2,867 lines, Stata
  16). The tables start at these lines:

  | Tables | Line |
  |---|---|
  | 2.1 | 13 |
  | 2.5 | 242 |
  | 2.6–2.10 | 513–640 |
  | 4.4–4.5 | 1084 |
  | 5.1–5.9 | 1144–1420 |
  | 7.2–7.7 | 1485–1854 |
  | 8.2–8.7 | 1936–2134 |
  | 9.1–9.6 | 2150–2381 |
  | 10.1–10.4 | 2456–2582 |
  | 11.1–11.3 | 2669–2765 |

- **Data module.** `bal_data.py`:
  - `read()` returns six data sets from plm 2.6-7: `grunfeld`, `gasoline`,
    `produc`, `wages`, `cigar` and `hedonic`.
  - `read()` returns three more from open copies: `crime` (Wooldridge
    `crime4`), `wagepan` (Wooldridge) and `patents` (Cameron–Trivedi
    `racd09data.dta`).
  - Builder functions (`wages`, `productivity`, `cigarettes`, `union`, …)
    make the analysis variables.
  - `python bal_data.py` writes the CSVs the do-files read, into
    `~/.cache/baltagi-data/csv`.
- **Planned scripts.**
  - 9 chapter scripts (`ch02`–`ch05`, `ch07`–`ch11`). `ch02` exists.
  - About 60 ids, all present in the do-files. About 50 can be checked
    against Stata (✅) and 0 need Monte Carlo (🎲).
  - About 12 tables are not comparable (⛔) because the data or the
    StatsPAI function is missing.
- **Out of scope.**
  - Chapter 6 (no output in Negash's log).
  - Chapters 12–13 (Negash marks them "Data Not Available").
  - The tables listed as ⛔ below.

## Chapter plan

The Python ids must match the ids the do-files already write; they are
listed per chapter. In every row the Stata reference is the existing do-file
line. Do not change the do-files unless a Python id cannot match.

### ch02_one_way.py — The One-Way Error Component Regression Model (exists)
Ids:
- `ex2_1_*` (Grunfeld, Table 2.1)
- `ex2_5_*` (gasoline, Table 2.5)
- `ex2_6_*` (public capital `produc`, Tables 2.6–2.10)

Each has the suffixes `_ols`, `_be`, `_fe`, `_fe_F`, `_re`, `_re_sig`,
`_mle`, `_mle_ll`, `_mle_lr` and `_pa`. Check with `tools/compare.py`;
no new work.

### ch03_two_way.py — The Two-Way Error Component Regression Model
Original: Negash has no separate Chapter 3 block. The do-file follows the
book's two-way Grunfeld example.

Data: `read("grunfeld")` (10 firms × 20 years).

| Example id | What the book computes | StatsPAI | Stata (stata/ch03.do) | Parity |
|---|---|---|---|---|
| ex3_1_fe | Two-way FE (firm and year), invest on value, cap | `sp.panel(d, "invest ~ value + cap", entity="firm", time="year", method="twoway")` | `xtreg invest value cap i.year, fe` | ✅ |
| ex3_1_year_F | F test of the year effects | `sp.test` on `sp.regress("invest ~ value + cap + C(firm) + C(year)")` | `testparm i.year` | ✅ |
| ex3_1_twoway | The same coefficients from LSDV (value, cap only) | `sp.regress(... + C(firm) + C(year))` | `pkeep … value cap` | ✅ |
| ex3_1_joint_F / ex3_1_firm_F | Joint F test of firm and year effects; firm effects alone | `sp.test` | `testparm i.firm i.year`, `testparm i.firm` | ✅ |
| (gap) sec3_twoway_re | Two-way RE (Swamy–Arora, Wallace–Hussain, Amemiya) from Baltagi's Table 3.1 | no StatsPAI function for two-way RE | no built-in Stata command (`xtreg, re` is one-way) | ⛔ |

Effort: S.

### ch04_tests.py — Test of Hypotheses with Panel Data
Original: Negash line 1084 (Tables 4.4–4.5). Data: `grunfeld`.

| Example id | What the book computes | StatsPAI | Stata (stata/ch04.do) | Parity |
|---|---|---|---|---|
| ex4_1_chow | Chow test of poolability across firms (F with 27 and 170 df) | RSS of the pooled `sp.regress` and of `sp.regress("invest ~ C(firm) + C(firm):value + C(firm):cap")` | the same by hand | ✅ |
| ex4_2_bp / ex4_2_honda | Breusch–Pagan LM for random effects; Honda = √LM | `sp.panel(..., method="re").bp_lm_test()` | `xttest0`, `r(lm)` | ✅ |
| ex4_4_hausman | Hausman FE vs RE | `sp.hausman(fe, re)` | `hausman fe re` | ✅ |
| ex4_5_hausman | Hausman between vs RE | `sp.hausman(be, re)` | `hausman be re` | ✅ (check the sign/ordering: Stata takes the consistent estimator first) |

Effort: S.

### ch05_heteroskedasticity_serial.py — Heteroskedasticity and Serial Correlation in the Error Component Model
Original: Negash lines 1144–1480. Data: `grunfeld`.

| Example id | What the book computes | StatsPAI | Stata (stata/ch05.do) | Parity |
|---|---|---|---|---|
| ex5_1 / ex5_1_ar | Table 5.1: RE with AR(1) remainder, Baltagi–Wu LBI | `sp.xtregar(d, "invest", ["value","cap"], id="firm", time="year", method="re", lbi=True)` | `xtregar …, re lbi` | ✅ (also ρ, σu, σe, θ, DW, LBI) |
| ex5_2 / ex5_2_ar | Table 5.2: the same on an unequally spaced panel (1951, 1952 dropped) | the same on the subset | `if year != 1951 & year != 1952` | ✅ |
| (gap) ex5_3 | Table 5.3: joint LM test of RE and AR(1) (Baltagi–Li) | no StatsPAI function | `xttest1` (SSC, installed) | ⛔ → gap. Add `psc ex5_3_* r(...)` to ch05.do only if StatsPAI gains it. |
| ex5_5 / ex5_5_het | Table 5.5: common ρ and heteroskedastic panels (FGLS); heteroskedastic only | `sp.panel_fgls(d, "invest", ["value","cap"], id="firm", time="year", panels="heteroskedastic", corr="ar1")`; `corr="independent"` | `xtgls …, corr(ar1) panels(heteroskedastic)` | ✅ |
| ex5_6 | Table 5.6: panel-specific ρ, heteroskedastic | `corr="psar1"` | `corr(psar1)` | ✅ |
| ex5_7 / ex5_7_corr | Table 5.7: panel-specific ρ with cross-section correlation; correlation only | `panels="correlated"` | `panels(correlated)` | ✅ |
| (gap) ex5_8 | Table 5.8: OECD unemployment (Nickell et al.) | — | — | ⛔ no open data |
| ex5_9 / ex5_9_rho | Table 5.9: Wooldridge test for serial correlation | `sp.xtserial(d, "invest", ["value","cap"], id="firm", time="year")` | `xtserial` (SSC, installed) | ✅ |

Effort: M.

### ch07_simultaneous.py — Simultaneous Equations with Error Components
Original: Negash lines 1485–1935.

Data:
- `read("crime")` (90 NC counties × 1981–87, from Wooldridge `crime4`;
  `lcrmrte` etc.)
- `bal_data.wages()` (Cornwell–Rupert, 595 × 7)

| Example id | What the book computes | StatsPAI | Stata (stata/ch07.do) | Parity |
|---|---|---|---|---|
| ex7_1_fe2sls / ex7_1_be2sls | Crime: FE-2SLS and BE-2SLS, lprbarr and lpolpc endogenous, ltaxpc and lmix instruments | `sp.xtivreg(d, "lcrmrte", x, endog=["lprbarr","lpolpc"], instruments=["ltaxpc","lmix"], id="county", time="year", method="fe"/"be")` | `xtivreg …, fe` / `be` | ✅ |
| ex7_2 | Table 7.2: EC2SLS (Baltagi) | `sp.xtivreg(..., method="re", ec2sls=True)` | `xtivreg …, ec2sls` | ✅ |
| ex7_3 | Table 7.3: G2SLS (Balestra–Varadharajan-Krishnakumar) | `sp.xtivreg(..., method="re")` | `xtivreg …, re` | ✅ |
| (gap) ex7_4 | Table 7.4: FE-3SLS, growth and foreign aid (Brückner) | — | — | ⛔ no open data |
| ex7_5_gls / ex7_5_within | Table 7.5: Mincer wage equation, RE-GLS and within | `sp.panel(method="re"/"fe")` | `xtreg, re` / `fe` | ✅ |
| ex7_6 | Table 7.6: Hausman–Taylor, endogenous exper, exp2, wks, ms, union, ed | `sp.xthtaylor("lwage ~ …", d, id="id", time="year", endog=[...])` | `xthtaylor …, endog(…)` | ✅ |
| ex7_7 | Table 7.7: Amemiya–MaCurdy | `sp.xthtaylor(..., method="amacurdy")` | `xthtaylor …, amacurdy` | ✅ |

Effort: M.

The crime data are Wooldridge's `crime4`, the same panel as plm's `Crime`
that Baltagi uses. Variable names differ (`lcrmrte` vs `lcrmrte`; check the
`d81`–`d87` dummies against the do-file's list).

### ch08_dynamic.py — Dynamic Panel Data Models
Original: Negash lines 1936–2150.

Data: `bal_data.cigarettes()` (Baltagi's cigarette demand, 46 states ×
1963–92). The do-file reads it as `cigarettes.csv`.

| Example id | What the book computes | StatsPAI | Stata (stata/ch08.do) | Parity |
|---|---|---|---|---|
| ex8_2 / ex8_2_tests | Table 8.2: Arellano–Bond, two-step robust (Windmeijer), collapsed instruments; AR(1), AR(2), Sargan, Hansen | `sp.xtabond(d, "lnc", x, id="state", time="yr", method="difference", twostep=True, robust=True, collapse=True)` | `xtabond2 …, gmm(L.lnc, collapse) iv(…) noleveleq robust twostep` | ✅ |
| ex8_2_onestep / _tests | The same, one-step robust | `twostep=False` | without `twostep` | ✅ |
| ex8_3 / ex8_3_tests / ex8_3_onestep / _tests | Table 8.3: system GMM, two-step and one-step | `sp.xtabond(..., method="system", collapse=True)` | `xtabond2` without `noleveleq` | ✅ |
| (gap) ex8_4 / ex8_5 | Tables 8.4–8.5: Keane–Runkle in levels and in differences | no StatsPAI function | `xtkr` (installed) | ⛔ → gap |
| (gap) ex8_6 / ex8_7 | Tables 8.6–8.7: democracy equation (Acemoglu et al.) | — | — | ⛔ Negash shows no output; no data in `bal_data` |

Effort: M. Match the instrument set exactly. `iv(lnrp lnrpn lnrdi dum…)`
puts the exogenous variables as IV-style instruments in the differenced
equation (and in levels for the system estimator). Check how `sp.xtabond`
treats `x`: it may instrument them in both equations by default.

### ch09_unbalanced.py — Unbalanced Panel Data Models
Original: Negash lines 2150–2455.

Data:
- `read("hedonic")` (Harrison–Rubinfeld, 506 tracts in 92 towns,
  unbalanced)
- `bal_data.productivity()` (`produc` with region; the "private" and
  "other" variables Negash's Table 9.5 uses are rebuilt from `pc` and
  `util` — see pitfalls)

| Example id | What the book computes | StatsPAI | Stata (stata/ch09.do) | Parity |
|---|---|---|---|---|
| ex9_1_ols / _fe / _re / _re_sig | Hedonic housing: OLS, within, RE | `sp.regress`, `sp.panel(entity="townid", method="fe"/"re")` | `regress`, `xtreg, fe` / `re` | ✅ (unbalanced RE: Stata's default `re` is the Swamy–Arora variant for unbalanced panels; compare θ by group) |
| ex9_3 / ex9_3_sig | Table 9.3: Swamy–Arora | `sp.panel(..., method="re")` with the SA option if it has one | `xtreg, sa` | ✅. If `sp.panel` has no `sa` switch, document the difference from `re`. |
| ex9_2 / ex9_2_ll | Table 9.2: ML RE | `sp.mixed(d, "mv", x, group="townid", method="ml")` | `xtreg, mle` | ✅ |
| ex9_5 / ex9_5_var / ex9_5_ll | Table 9.5: nested error components (state within region), ML | `sp.mixed(d, "gsp", x, group=["region","state"], method="ml")` | `mixed … \|\| region: \|\| state:, mle` | ✅ (variance components and log L) |
| ex9_6 / ex9_6_var / ex9_6_ll | Table 9.6: the same, REML | `method="reml"` | `, reml` | ✅ |

Effort: M.

### ch10_limited_dependent_I.py — Count panel models (Baltagi's Chapter 10 tables on R&D and patents)
Original: Negash lines 2456–2668.

Data: `read("patents")`. This is Hall–Griliches–Hausman's patents data,
`racd09data.dta` from Cameron–Trivedi, read as `patents.csv`. It has 346
firms × 5 years with `pat`, `logr`–`logr5`, `logk`, `scisect` and year
dummies.

| Example id | What the book computes | StatsPAI | Stata (stata/ch10.do) | Parity |
|---|---|---|---|---|
| ex10_1 | Table 10.1: Poisson FE (conditional) | `sp.fepois("pat ~ logr + … + dyear5 \| obsno", d, vcov="iid")` | `xtpoisson pat …, fe` | ✅ (conditional and dummy-variable Poisson give the same β and OIM SEs. Firms with all-zero counts are dropped in both.) |
| ex10_2 / ex10_2_ll | Table 10.2: NB FE (HHG conditional) | `sp.xtnbreg(data=d, y="pat", x=x, entity="obsno", time="year", model="fe")` | `xtnbreg …, fe` | ✅ |
| (gap) ex10_3 | Table 10.3: Poisson RE (gamma) | no StatsPAI function (no RE Poisson) | `xtpoisson …, re` | ⛔ → gap. Add the Stata side only when StatsPAI gains it. |
| ex10_4 / ex10_4_ll | Table 10.4: NB RE, + logk, scisect | `sp.xtnbreg(..., model="re")` | `xtnbreg …, re` | ✅ |

Effort: S. The data come from Cameron–Trivedi, not Baltagi's own file. Check
N and Negash's coefficients (line 2456 ff.) first, and say in the header
whether they match.

### ch11_limited_dependent_II.py — Binary panel models (Baltagi's Chapter 11)
Original: Negash lines 2669–2867.

Data: `bal_data.union()` (Vella–Verbeek union panel built from Wooldridge
`wagepan`, 545 men × 1980–87).

| Example id | What the book computes | StatsPAI | Stata (stata/ch11.do) | Parity |
|---|---|---|---|---|
| (gap) ex11_1 | Table 11.1: conditional logit, female LFP (Fernández-Val) | — | — | ⛔ no open data |
| (gap) ex11_2 | Table 11.2: RE probit, female LFP | — | — | ⛔ no open data |
| ex11_3_gh / _ll | Table 11.3: RE probit of union membership, 12-point Gauss–Hermite | `sp.panel_probit(d, "union", x, id="nr", time="year", method="re", n_quadrature=12)` | `xtprobit …, re intmethod(ghermite) intpoints(12)` | ✅ (non-adaptive on both sides; check that StatsPAI's quadrature is non-adaptive) |
| ex11_3 / _ll | The same with Stata's default adaptive quadrature | `sp.panel_probit` | `xtprobit …, re` (mvaghermite, 12) | ✅ if StatsPAI's quadrature is adaptive, else ⚠️ (report the difference) |
| ex11_3_q50 / _ll | 50 points | `n_quadrature=50` | `intpoints(50)` | ✅ |

Effort: S.

## Book-specific pitfalls

- **plm factors.** In `wages`, `fem`, `blk`, `south`, `smsa`, `ind`, `ms`
  and `union` are factors ("yes"/"no" etc.). `bal_data.wages()` turns them
  into 0/1. Use it, not `read("wages")`, so that Python and Stata see the
  same numbers.
- **Table 9.5 variables.** Negash's "public capital productivity" file is
  not published. `bal_data.productivity()` rebuilds it from plm `Produc`:
  "private" = `pc`, "other" = `util`, and region from Produc's `region`.
  This is a reconstruction. Compare to Negash's numbers at line 2318 and
  record whether they match.
- **RE variants.** Stata's `xtreg, re` uses Swamy–Arora (with the
  unbalanced-panel θ by group); plm's default is also Swamy–Arora, and
  Baltagi prints several. Keep the do-file option and the StatsPAI option
  aligned per id.
- **`xtreg, mle` vs `mixed`.** They give the same estimates, but log L
  differs by a constant if one is REML. `ex9_2` uses `xtreg, mle`, so
  StatsPAI must use ML.
- **xtabond2 tests.** `e(sargan)` is from the one-step non-robust weight
  matrix even after `twostep`; `e(hansen)` is from the two-step one. Name
  the StatsPAI statistic that matches each.
- **CSV hand-off.** The do-files read `$csv/*.csv` written by
  `python bal_data.py`. Run it once after any change to the builders.

## StatsPAI gaps found while planning

- No joint LM test for random effects and AR(1)/MA(1) remainder
  disturbances (Baltagi–Li 1995; Stata `xttest1`).
- No Keane–Runkle forward-filtering 2SLS for panels (Stata `xtkr`).
- No random-effects Poisson (gamma or normal heterogeneity; Stata
  `xtpoisson, re`).
- No two-way random-effects estimator (Swamy–Arora, Wallace–Hussain,
  Amemiya; R plm `effect="twoways"`), which Baltagi's Chapter 3 uses.
- Check: whether `sp.panel(method="re")` offers the Stata `sa` and the
  unbalanced-panel variants (`ex9_3`).

## Suggested order

1. ch03, ch04 (S; Grunfeld).
2. ch05 (M; xtregar/xtgls options).
3. ch07, ch09 (M).
4. ch08 (M; instrument sets).
5. ch10, ch11 (S).
