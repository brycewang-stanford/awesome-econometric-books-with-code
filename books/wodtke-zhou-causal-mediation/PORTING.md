# Porting plan: Wodtke and Zhou, *Causal Mediation Analysis*

Status: done (2026-12-08, StatsPAI 1.47.0): 4 chapter scripts (ch03–ch06), 44 results compared with
Stata 18, 44 ✅. The IPW, regression-with-residuals, multiply robust and DML estimators are not
covered (StatsPAI gaps). The scripts, not this plan, are authoritative for ids and specifications;
results and what is not covered are in [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md).

The book estimates the following, mostly with the authors' Stata module
`cmed` (and R package `cmedR`), on five data sets (NLSY79, JOBS II, plough use, Brader et al.,
Crimean Tatars):

- natural direct and indirect effects (ch. 3);
- interventional effects under exposure-induced confounding (ch. 4);
- path-specific effects with several mediators (ch. 5);
- multiply robust and debiased machine-learning (DML) estimators (ch. 6).

The port covers every table and figure program of chapters 3–6.

## Scope

- **Book's code:** `original/code/ch3`–`ch6`, one folder per table or figure, each with a `.do`
  and an `.R` program (29 pairs, 14,772 lines in all). The do-files call the authors' Stata
  module in `original/cmed/` (`cmed.ado` dispatching to `linmed`, `medsim`, `impcde`, `ipwmed`,
  `ipwcde`, `rwrlite`, `ventsim`, `ipwvent`, `linpath`, `pathimp`, `ipwpath`, `mrmed`,
  `dmlmed`, `mrpath`, `dmlpath` … and their `*bs` bootstrap wrappers). The R programs call
  `cmedR` (`original/cmedR/R/*.R`). **The do-files are the Stata reference as written.**
- **Data module:** `cma_data.py`, `read(name)` for `nlsy79BK_ed2` (5,583 × 38),
  `Jobs-NoMiss-Binary` (902 × 16), `plowUse` (234 × 57), `Brader_et_al2008` (265 × 25) and
  `tatar` (427 × 22).
- **Planned scripts** (book chapter numbers): ch03, ch04, ch05, ch06 — **4 scripts, about 87
  examples**: about 38 ✅, 7 🎲, 42 ⛔. Almost all the ⛔ come from **StatsPAI gaps**: there
  are no IPW, regression-with-residuals, multiply robust or DML mediation estimators. Stata
  (`cmed`) runs all of them, so each ⛔ becomes ✅ once the function exists.
- **Out of scope:** the figures' graphics (histograms, contour plots); compute the numbers behind
  them. Chapters 1–2 and 7 have no code.

## Stata setup for the reference do-files

- **cmed is not installed in Stata on this machine.** Do not `net install` it from GitHub: put
  `adopath ++ "<repo>/books/wodtke-zhou-causal-mediation/original/cmed"` at the top of each
  `stata/chNN.do`, so the pinned copy in `original/` is used.
- **Dependencies, all installed** (`ado/plus`):
  - `parallel` (`p/parallel.ado`)
  - `rforest` (`r/rforest.ado`)
  - lassopack's `lasso2`, `cvlasso`, `rlasso`
- **Stata 18 built-ins that serve as second references:** `mediate` (natural effects with
  linear, logit or probit models: `ado/base/m/mediate.ado`), `teffects ra/ipw/aipwls`.
  `sp.mediate(inference="robust")` is documented to reproduce Stata 18 `mediate` (points to
  1e-9).
- **Bootstrap runs.** The do-files bootstrap with `reps(2000) parallel seed(<one seed per
  core>)`, where the cores are `floor(0.75·ncores)`. The draws therefore depend on the number of
  cores, and the bootstrap SEs and CIs are not reproducible across machines, even in Stata:
  🎲. For parity, run the do-files **without** `reps()` (point estimates only). Bootstrap
  only in a separate, documented 🎲 step with `reps(200)` or so: 2,000 reps of `cmed sim` take
  hours (`table_4-5.do:128` warns).

## Chapter plan

Common NLSY79 set-up (`nlsy79BK_ed2`):

- `std_cesd_age40 = std(cesd_age40)` (Stata `egen std()`: mean 0, SD with n−1, computed on the
  analytic sample after `drop if missing(...)`).
- C = `female black hispan paredu parprof parinc_prank famsize afqt3`.
- D = `att22`.
- M = `ever_unemp_age3539` (ch. 3), or L = `ever_unemp_age3539` and
  M = `log_faminc_adj_age3539` (ch. 4).
- M1 = `ever_unemp_age3539`, M2 = `log_faminc_adj_age3539` (ch. 5–6).
- Analytic N (probe): **3,497** (ch. 3: Y, D, M, C complete), **3,334** (ch. 4–6, with the
  income mediator), **3,682** (Table 3.1: Y, D, M, `momcol`).

### ch03_natural_effects.py — Natural direct and indirect effects

Originals:

- `code/ch3/table_3-1` … `table_3-5`, `table_3-7`
- `figure_3-7`, `figure_3-8`, `figure_3-10`

Data:

- `read("nlsy79BK_ed2")`.
- `read("Jobs-NoMiss-Binary")` (902 obs) for Table 3.7 and Figure 3.10: C = `econ_hard sex age
  nonwhite educ income`, D = `treat`, M = `job_seek` (1–5), Y = `work1` (0/1).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_cells | cell means of std. CES-D by `momcol × att22 × ever_unemp` (`momcol = momedu ≥ 13`) | table_3-1.do:14-26 | pandas groupby | `bysort momcol att22: tabstat …` | ✅ |
| ex3_1_ate | `reg Y i.att22##i.momcol` + `margins, dydx(att22)` | 31-32 | `sp.regress("y ~ C(att22)*C(momcol)", d)` + `sp.margins(res, variables=["att22"])` | the do-file | ✅ |
| ex3_1_cde | `reg Y i.att22##i.M##i.momcol` + `margins, dydx(att22) at(M=(0 1))` | 35-36 | idem + `at={"ever_unemp_age3539": [0, 1]}` | do-file | ✅ |
| ex3_1_nde_nie | nonparametric plug-in NDE/NIE from predicted cell means (lines 39-70) | 39-70 | pandas from `sp.regress` predictions | do-file | ✅ |
| ex3_2_lin_nointer | `cmed linear Y M D = C, nointer`: NDE, NIE, ATE (product of coefficients) | table_3-2.do:33 | `sp.mediate(d, y, "att22", M, C, interaction=False, inference="delta")` | do-file (`linmed`) and `mediate (Y C) (M C) (att22)` | ✅ |
| ex3_2_cde_nointer | `…, nointer m(0)`: CDE(0) | 36 | `sp.four_way_decomposition(d, y, "att22", M, C, m0=0)` CDE | do-file | ✅ |
| ex3_2_lin_inter | with D×M interaction | 40 | `sp.mediate(..., interaction=True, inference="robust")` | do-file | ✅ |
| ex3_2_cde_inter | interaction, `m(0)` | 43 | `sp.four_way_decomposition(..., m0=0)` | do-file | ✅ |
| ex3_2_lin_cx / _cde_cx | `cxd cxm`: C×D and C×M interactions | 47-50 | **no option** for covariate–treatment/mediator interactions (gap 1) | do-file | ⛔ ×2 |
| ex3_3_sim_nointer | `cmed sim ((regress) Y) ((logit) M) D = C, nsim(2000) nointer`: Monte Carlo g-computation | table_3-3.do:33-36 | `sp.mediate(..., mediator_model="logit", interaction=False, inference="robust")` (analytic) | `mediate (Y C) (M C, logit) (att22)` (exact) ✅; `cmed sim` differs by MC error | ✅ vs `mediate` |
| ex3_3_cde_imp | `cmed impute ((regress) Y) M D = C, m(0) nointer` | 39 | `sp.regress` + `sp.margins(at={M: 0})` (regression imputation) | do-file | ✅ |
| ex3_3_sim_cx | `cmed sim …, cxd cxm` | 43 | gap 1 | do-file | ⛔ |
| ex3_3_cde_imp_cx | `cmed impute …, m(0) cxd cxm` | 46 | `sp.regress` with `att22*(C)` and `M*(C)` terms + `sp.margins(variables=["att22"], at={M: 0})` | do-file | ✅ |
| ex3_4_ipw | `cmed ipw Y M D = C, censor(1 99)`: IPW NDE/NIE/ATE with weights censored at the 1st/99th percentiles | table_3-4.do:33 | **no IPW mediation estimator** (gap 2) | do-file (`ipwmed`) | ⛔ |
| ex3_4_ipw_cde | `cmed ipw Y ((logit) M) D = C, m(0) censor(1 99)` | 36 | gap 2 | do-file (`ipwcde`) | ⛔ |
| ex3_5_boot / ex3_5_boot_cde | Table 3.5: 2,000 bootstrap reps of the IPW estimates, percentile CIs and bootstrap sign p-values | table_3-5.do:33-84 | depends on gap 2 | do-file | ⛔ ×2 |
| ex3_7_hist / ex3_8_kdens | Figures 3.7–3.8: bootstrap distribution of the IPW NIE, 2.5/97.5 centiles (−.0295, .0034) | figure_3-7.do:34-60, figure_3-8.do:34-61 | depends on gap 2 | do-file | ⛔ ×2 |
| ex3_7_lin / ex3_7_lin_cde | JOBS: `cmed linear Y M D = C` and `m(4)` (reps 2000) | table_3-7.do:39-40 | `sp.mediate(...)`, `sp.four_way_decomposition(..., m0=4)` | do-file | ✅ ×2 (points) |
| ex3_7_sim | `cmed sim ((logit) Y) ((regress) M) D = C, nsim(1000)` | 43 | `sp.mediate(..., outcome_model="logit", mediator_model="linear", inference="robust")` | `mediate (work1 C, logit) (job_seek C) (treat)` | ✅ vs `mediate` |
| ex3_7_imp_cde | `cmed impute ((logit) Y) M D = C, m(4)` | 44 | `sp.logit` + `sp.margins(variables=["treat"], at={"job_seek": 4})` | do-file | ✅ |
| ex3_7_ipw / _ipw_cde | IPW, as Table 3.4 | 47-48 | gap 2 | do-file | ⛔ ×2 |
| ex3_7_boot | bootstrap CIs (reps 2000, parallel seeds) | 39-48 | `n_boot=` options | do-file | 🎲 PARITY_MC |
| ex3_10_sens | Figure 3.10: bias-adjusted NDE/NIE grid `NDE − δ_UY·δ_DU`, δ ∈ [−.1, .1] step .01 | figure_3-10.do:30-60 | arithmetic on the ex3_7_lin estimates (441 cells; compare the grid with `("grid", 0.01)`) | do-file | ✅ |

28 examples (16 ✅, 1 🎲, 11 ⛔). Effort M.

### ch04_exposure_induced_confounding.py — Interventional effects

Originals: `code/ch4/table_4-1` … `table_4-5`, `figure_4-9`, `figure_4-10`.
Data:

- `read("nlsy79BK_ed2")`: L = `ever_unemp_age3539`, M = `log_faminc_adj_age3539` (also the
  level `faminc_adj_age3539`); `m(10.82)` ≈ log $50,000.
- `read("plowUse")`, prepared as in `figure_4-9.do:20-32`:
  - drop rows with missing `women_politics plow ln_income agricultural_suitability
    tropical_climate large_animals rugged polity2_2000`;
  - `plow = round(plow)`, `women_politics /= 100`;
  - `authGov = recode(polity2_2000, −10/−6 = 1, −5/5 = 2, 6/10 = 3)`. **`authGov` is
    derived; it is not in the file.**
  - C = `agricultural_suitability tropical_climate large_animals rugged`, D = `plow`,
    L = `authGov`, M = `ln_income`, Y = `women_politics`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_cells | cell means by `momcol × att22 × incgt50k × ever_unemp` | table_4-1.do:14-29 | pandas | `tabstat` | ✅ |
| ex4_2_rwr_level / _rwr_level_cde | `cmed linear Y faminc (L) D = C` [and `m(50000)`]: regression-with-residuals (`rwrlite`) OE, IDE, IIE, CDE | table_4-2.do:34-37 | **no RWR estimator** (gap 3) | do-file | ⛔ ×2 |
| ex4_2_rwr_log / _rwr_log_cde | same with log income, `m(10.82)` | 41-44 | gap 3 | do-file | ⛔ ×2 |
| ex4_2_rwr_cx / _rwr_cx_cde | `cxd cxm lxm` | 48-51 | gaps 1, 3 | do-file | ⛔ ×2 |
| ex4_3_sim / ex4_3_sim_cde | `cmed sim ((regress) Y) ((regress) M) ((logit) L) D = C, nsim(2000)` (`ventsim`) and `mvalue(10.82)` | table_4-3.do:34-40 | `sp.mediate_interventional(d, y, "att22", M, C, tv_confounders=[L], n_mc=2000)` — check its model for L (logit) and its effect names (IDE/IIE/OE) | do-file | 🎲 ×2 (both Monte Carlo; compare with a tolerance) |
| ex4_3_sim_cx / _sim_cx_cde | same with `cxd cxm lxm` | 44-47 | gap 1 | do-file | ⛔ ×2 |
| ex4_4_ipw / _ipw_cde / _ipw_cx / _ipw_cx_cde | `cmed ipw Y ((regress) M) ((logit) L) D = C, censor(1 99)` (`ipwvent`, `ipwcde`), with and without `cxd lxd` | table_4-4.do:34-44 | gap 2 | do-file | ⛔ ×4 |
| ex4_5_boot | Table 4.5: bootstrap CIs and p-values for the RWR, simulation and IPW estimates | table_4-5.do:47-127 | gaps 2–3 | do-file | ⛔ |
| ex4_9_models | Figure 4.9 inputs: `reg M D C`, `glm Y i.D##c.M L C, family(binomial) link(logit)` (fractional outcome), `ologit L D C` | figure_4-9.do:86-100 | `sp.regress`, `sp.glm(family="binomial", link="logit")`, ordered logit (check `sp.ologit`) | do-file | ✅ |
| ex4_9_rwr / ex4_9_ipw | plough data: `cmed linear Y M (L) D = C` [`m(7.5)`] and `cmed ipw … ((ologit) L) …, censor(3 97)` | 52-80 | gaps 2–3 | do-file | ⛔ ×2 |
| ex4_9_custsim | program `custsim`: Monte Carlo interventional effects with an ordered-logit L, a normal M and a fractional-logit Y (`rbinomial(100,p)/100`) | 86-300 | numpy simulation on top of the ex4_9_models fits | do-file | 🎲 |
| ex4_10_sens | Figure 4.10: bias-adjusted IDE/OE grid around the RWR estimates | figure_4-10.do:39-70 | depends on gap 3 | do-file | ⛔ |

21 examples (2 ✅, 3 🎲, 16 ⛔). Effort M once gap 3 is closed, S now (only ✅ and 🎲 rows).

### ch05_path_specific_effects.py — Multiple mediators and path-specific effects

Originals: `code/ch5/table_5-1`, `5-2`, `5-4`, `5-5`, `5-6`, `5-8`, `5-9`, `figure_5-6`.
Data:

- `read("nlsy79BK_ed2")` (M1 = `ever_unemp_age3539`, M2 = `log_faminc_adj_age3539`).
- `read("Brader_et_al2008")` (Tables 5.8–5.9, Figure 5.6), prepared as in `table_5-8.do:20-43`:
  - drop rows with missing `immigr emo p_harm tone_eth ppage ppeducat ppgender ppincimp` (265
    rows remain in the file);
  - `std_immigr = std(4 − immigr)`;
  - dummies from `tab ppeducat, gen()`: the codes are 3/4/5/6, so `hs`=4, `sc`=5, `ba`=6;
  - `female` = `ppgender == 4`;
  - C = `ppage female hs sc ba ppincimp`, D = `tone_eth`, M1 = `p_harm`, M2 = `emo`,
    Y = `std_immigr`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_m1_nointer / _m1_inter / _m2_nointer / _m2_inter | `cmed linear` with each mediator alone, with/without D×M | table_5-1.do:50-78 | `sp.mediate(..., interaction=…)` | do-file | ✅ ×4 |
| ex5_2_joint_nointer / _joint_inter | `cmed linear Y (M2 M1) D = C`: joint NDE/NIE through both mediators | table_5-2.do:47-53 | `sp.mediate_paths(d, y, "att22", [[M1, M2]], C, interaction=…)` (one mediator block) — or check whether `sp.mediate` accepts several mediators | do-file | ✅ ×2 |
| ex5_2_joint_ipw | `cmed ipw Y (M2 M1) D = C, censor(1 99)` | 59 | gap 2 | do-file | ⛔ |
| ex5_4_cells | cell means (as Table 4.1) | table_5-4.do:14-29 | pandas | `tabstat` | ✅ |
| ex5_5_paths_nointer / _paths_inter | `cmed linear Y (M2 M1) D = C, paths [nointer]` (`linpath`): PSE D→Y, D→M2→Y, D→M1→Y | table_5-5.do:47-53 | `sp.mediate_paths(d, y, "att22", [M1, M2], C, interaction=…)` — mediators **in causal order, M1 first** (the do-file lists `(M2 M1)`, last first); match `decomposition` type to cmed's | do-file | ✅ ×2 |
| ex5_5_paths_ipw | `cmed ipw …, paths` (`ipwpath`) | 59 | gap 2 | do-file | ⛔ |
| ex5_6_pathimp / _pathimp_w | `cmed impute ((regress) Y) (M2 M1) D = C, paths nointer`, and with `((logit) D)` (imputation-based weighting) | table_5-6.do:47-56 | `sp.mediate_paths(..., interaction=False)` and `ps=True` | do-file | ✅ ×2 (the authors note R and Stata differ slightly here — compare with Stata) |
| ex5_8_paths_nointer / _paths_inter | Brader: `cmed linear …, paths [nointer]` | table_5-8.do:57-64 | `sp.mediate_paths` | do-file | ✅ ×2 |
| ex5_8_paths_ipw | Brader `ipwpath` | 71 | gap 2 | do-file | ⛔ |
| ex5_9_pathimp_nointer / _pathimp_inter | Brader `cmed impute …, paths [nointer]` | table_5-9.do:57-64 | `sp.mediate_paths` | do-file | ✅ ×2 |
| ex5_9_pathimp_cxd | `…, paths cxd` | 71 | gap 1 | do-file | ⛔ |
| ex5_6_fig_pse / ex5_6_fig_sens | Figure 5.6: `pathimp` PSE_DY, calibration regressions (`reg std_immigr …`, `reg female …`, `reg ba …`) and the bias grid δ_UY ∈ [0, 2.1], δ_DU ∈ [−.5, .5] | figure_5-6.do:45-90 | `sp.mediate_paths`, `sp.regress`, arithmetic | do-file | ✅ ×2 |
| ex5_0_boot | bootstrap CIs of Tables 5.1–5.9 (reps 2000, parallel seeds) | all | `n_boot=` | do-files | 🎲 ×2 (NLSY, Brader) |

23 examples (17 ✅, 2 🎲, 4 ⛔). Effort M. Check first how `cmed linear … paths` and
`sp.mediate_paths` define the path-specific effects (type I vs type II, `decomposition=`).

### ch06_ml_mediation.py — Multiply robust and debiased machine-learning estimators

Originals: `code/ch6/table_6-1` (278 lines), `6-2` (79), `6-3` (681), `6-4` (67), `6-5` (68).
Data: `read("nlsy79BK_ed2")`; `read("tatar")` (427 obs, complete on the variables used):
C = `kulak prosoviet_pre religiosity_pre land_pre orchard_pre animals_pre carriage_pre
otherprop_pre`, D = `violence`, M1–M3 = `fear_g1 fear_g2 fear_g3`, Y = `annex`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_ra | ATE by regression imputation (program `regimp`) | table_6-1.do:36-65 | `sp.g_computation(d, y, "att22", C)` | do-file; `teffects ra (Y C) (att22)` | ✅ |
| ex6_1_ipw | ATE by IPW, Hajek means (program `ipwate`) | 69-97 | `sp.ipw(..., normalize=True, trim=0.0)` | do-file; `teffects ipw (Y) (att22 C)` | ✅ |
| ex6_1_dr | AIPW without cross-fitting (program `drate`) | 101-159 | `sp.aipw(..., cross_fit=False, outcome_model="linear", trim=0.0)` (**default `trim=0.01` must be switched off**) | do-file; `teffects aipw (Y C) (att22 C)` | ✅ |
| ex6_1_dml | DML ATE with `rforest` (500 trees, leaf size 20), 5-fold cross-fitting, `set seed 60637` | 167-276 | `sp.dml(..., model="irm")` with a sklearn forest — **not the same learner** | do-file | ⛔ (forest implementations differ) |
| ex6_1_boot | bootstrap SEs, 2,000 reps (`bootstrap …: regimp/ipwate/drate`) | 64, 96, 158 | `n_boot=` / `sp.bootstrap` | `bootstrap` | 🎲 |
| ex6_2_mr_rmpw / ex6_2_mr | `cmed mr Y M D = C [, rmpw] censor(1 99)`: multiply robust NDE/NIE (`mrmed`) | table_6-2.do:54, 65 | **no multiply robust mediation estimator** (gap 4) | do-file | ⛔ ×2 |
| ex6_2_dml_rmpw / ex6_2_dml | `cmed dml Y M D = C, method(lasso) [rmpw] censor(1 99)` (`dmlmed`) | 60, 71 | **no DML mediation estimator** (gap 5) | do-file | ⛔ ×2 |
| ex6_3_mrvent | program `mrvent`: multiply robust interventional effects with L (logits for D, L; linear models), bootstrap | table_6-3.do:31-300 | gaps 3–4 | do-file | ⛔ |
| ex6_3_dmlvent | program `dmlvent`: DML interventional effects with `rforest` | 307-680 | gap 5 | do-file | ⛔ |
| ex6_4_mrpath / ex6_4_dmlpath | NLSY, 2 mediators: `cmed mr … paths` (`mrpath`), `cmed dml … paths method(lasso)` (`dmlpath`) | table_6-4.do:53-61 | gaps 4–5 | do-file | ⛔ ×2 |
| ex6_5_mrpath / ex6_5_dmlpath | Tatar, 3 mediators: same | table_6-5.do:53-61 | gaps 4–5 | do-file | ⛔ ×2 |

15 examples (3 ✅, 1 🎲, 11 ⛔). Effort S for the ✅ part. The ⛔ part is L once StatsPAI has
the estimators: DML needs the same learners on both sides, so compare the lasso variants
(`method(lasso)` uses lassopack's `lasso2`/`cvlasso`); for forests, compare only within a
tolerance.

## Book-specific pitfalls

- **cmed syntax.** `cmed <method> Y [mediators] [(L)] D = C [, options]`:
  - `(M2 M1)` lists several mediators, **last first**.
  - `((logit) M)` sets the model for a variable.
  - `m(#)`/`mvalue(#)` asks for the CDE at M = #.
  - `nointer` drops D×M.
  - `cxd cxm lxm lxd` add covariate/L interactions with D and M.
  - `paths` asks for path-specific effects.
  - `censor(p1 p2)` censors the IPW weights at the p1/p2 percentiles (computed with Stata's
    `_pctile`; use the same definition in Python).
  - `rmpw` selects the ratio-of-mediator-probability weighting variant.
  - Read `original/cmed/cmed.sthlp` and the per-method help files (`cmed_linear.sthlp`,
    `cmed_ipw.sthlp`, `cmed_impute.sthlp`, `cmed_simulate.sthlp`, `cmed_mr.sthlp`,
    `cmed_dml.sthlp`) before porting a table.
- **Evaluation point.** `linmed` evaluates effects at the covariate means, while
  `sp.mediate(inference="robust")` averages over the sample. With linear models and no C
  interactions, both give the same number; with `cxd`/`cxm` they would not (gap 1).
- **R and Stata differ in places.**
  - The authors note that the `cmed impute` (Tables 5.6, 5.9) and `cmed sim` / `cmed ipw`
    (Tables 4.3–4.4) estimates "differ slightly from those reported in the text, which are
    based on the R implementation". See `table_5-6.do:62-65`, `table_5-9.do:79-82`,
    `table_4-3.do:52-54` and `table_4-4.do:49`.
  - Compare StatsPAI with the **Stata** output, and quote the book's numbers in markdown.
- **Monte Carlo estimators.** `cmed sim`/`medsim`/`ventsim` use `nsim(2000)` draws, and
  `reps(2)` in Tables 3.3/4.3 only to avoid a long bootstrap. Their points carry MC error.
  Prefer Stata 18 `mediate` (analytic) as the exact reference for natural effects with
  logit/probit models.
- **Data preparation:**
  - Recodes: `momcol = recode(momedu, 0/12 = 0, 13/20 = 1)` (values above 20 or missing stay
    missing); `incgt50k = recode(faminc_adj_age3539, 0/49999.99 = 0, 50000/9999999 = 1)`.
  - `std()` is computed after the `drop if missing()` of each program, so it differs between
    tables with different analytic samples.
  - Brader dummies come from `tab, gen()` (see above).
  - plough `authGov`, rounding and `/100` (see above).
- **Paths and installs in the do-files.** `net install cmed …`, `ssc install …` and Windows
  `global figdir "C:\Users\…"` lines must be removed in `stata/chNN.do`; use the `adopath`
  line instead.
- **Seeds:** `set seed 3308004` (bootstrap/MC), `60637` (cross-fitting). The parallel
  bootstrap seeds are `3308004 + i` per core, so results depend on the core count.
- **The R programs** read `.RData`/`.RDS` copies with the same rows as the `.dta` files.
  `cmedR` is MIT-licensed and installed from GitHub; its source in `original/cmedR/R/` is the
  clearest statement of each estimator. Use it to write the missing StatsPAI functions (gaps
  2–5), not as a parity target.

## StatsPAI gaps found while planning

1. **No covariate–treatment / covariate–mediator / L–mediator interactions** (`cxd cxm lxm lxd`)
   in `sp.mediate`, `sp.four_way_decomposition` or `sp.mediate_paths` (covariates enter
   linearly only).
2. **No IPW mediation estimators:** natural effects (`ipwmed`), CDE (`ipwcde`), interventional
   effects (`ipwvent`) and path-specific effects (`ipwpath`), with percentile weight censoring.
3. **No regression-with-residuals estimator** (`rwrlite`, `rwrcde`) for interventional effects
   and CDEs under exposure-induced confounding. `sp.mediate_interventional` is a Monte Carlo
   g-computation only.
4. **No multiply robust mediation estimators** (`mrmed` incl. `rmpw`, `mrpath`, multiply robust
   interventional effects).
5. **No debiased machine-learning mediation estimators** (`dmlmed`, `dmlpath`, DML
   interventional effects) with cross-fitting and lasso/forest learners.
6. **No direct CDE function.** The CDE comes from `sp.four_way_decomposition(m0=)` (linear and
   at covariate means) or by hand via `sp.margins(at=)`. A `cde=`/`m=` option in `sp.mediate`
   would match `cmed … m(#)`.
7. Unchecked: whether `sp.mediate_paths`' type I/II decompositions match `linpath`/`pathimp`
   path definitions and ordering; and whether `sp.mediate_interventional` lets L follow a logit
   or ordered-logit model.

## Suggested order

1. ch03 ✅ rows (M): `sp.mediate` against both `cmed linear` and Stata 18 `mediate`; set up the
   `adopath` to `original/cmed` and the "no reps" parity run.
2. ch05 (M): `sp.mediate_paths` vs `linpath`/`pathimp` on NLSY and Brader; settle gap 7 first.
3. ch06 ✅ rows (S): RA/IPW/AIPW ATE against `teffects` and the do-file programs.
4. ch04 (S now): cell means, the model fits of Figure 4.9, and the `ventsim` Monte Carlo
   comparison.
5. All ⛔ rows wait for gaps 1–5. The StatsPAI problem report for this book will be mostly
   these five missing estimators; `original/cmedR/R/` has a reference implementation of each.
