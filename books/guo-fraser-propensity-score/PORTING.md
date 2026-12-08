# Porting plan: Guo and Fraser, *Propensity Score Analysis* (2nd ed.)

Status: **done** (2026-12-08, StatsPAI 1.47.0, Stata 18 MP). Nine chapter scripts
(`ch03`–`ch11`), 126 compared results: 118 ✅ · 0 ⚠️ · 8 ❌ (see `parity/PARITY.md`; StatsPAI
problems in `StatsPAI-problems/StatsPAI问题汇总-guo-fraser-propensity-score-done.md`). Deviations
from the plan below: the chapter 5 matching runs (greedy/Mahalanobis `psmatch2`, `optmatch`,
`boost`), `imbalance`, `hodgesl`, the Gehan test (log-rank reported instead) and the crossed
random-effects model are not covered, and chapter 5 balance after matching is computed on the
distributed survival samples `svl_1`–`svl_12` (the `post1`–`post12` files of 5.8.1 are not
distributed; ch5 `post1`–`post4` belong to 5.8.5); the ICCs on the zero boundary are kept in
`sec5_8_5_icc0_*`; chapter 8 compares population standard errors (StatsPAI has no sample ones)
and Section 8.4.2 uses `teffects nnmatch` per imputation; chapter 9 bootstraps on 50 resamples
drawn in NumPy (`psa_data.boot_counts`) and shared with Stata; `psmatch2 …, llr trim()`, the
Mplus models (6.5.3, 7.3.3), `gpscore`/`doseresponse` (10.5, 10.6.2) and the Monte Carlo of
11.2 are not covered. The port covers the book's worked examples:

- chapter 3, simulated selection scenarios;
- chapter 4, the treatment-effects (Heckit) model;
- chapter 5, greedy, optimal and Mahalanobis matching with post-matching analyses;
- chapter 6, subclassification;
- chapter 7, propensity-score weighting;
- chapter 8, Abadie–Imbens matching estimators;
- chapter 9, kernel/local-linear matching and PSM-DiD;
- chapter 10, multinomial and continuous-dose GPS;
- chapter 11, the selection-bias Monte Carlo and Rosenbaum bounds.

## Scope

- **Book's code** (`original/`):
  - `stata/`: the authors' syntax, one Word document per section (22 `.doc`/`.docx`, chapters
    3–11). Extract it with `textutil -convert txt <file> -output <scratch>/<name>.txt` (macOS).
    **Line numbers below refer to that textutil output, blank lines included.** The Word files
    also hold SAS (chapter 3 data generation), R (`optmatch`, sections 5.8.2 and 5.8.6) and
    Mplus (sections 6.5.3 and 7.3.3).
  - `r/`: 14 R Markdown files (2,983 lines) by Du, Sun and Guo that redo most sections with
    MatchIt, Matching, optmatch, WeightIt, sampleSelection, lme4, survival and rbounds.
  - **The Stata syntax is the reference.** Use the Rmd only where it adds something (it uses
    different defaults, e.g. MatchIt with replacement, see pitfalls).
- **Data module:** `psa_data.py`, 805 data sets named `ch<N>/<stem>`. Most are 50 multiple
  imputations: `ch4/g3ragg1…50`, and `ch8/g4*`/`g5*` (14 families × 50). `.dat`/`.raw` files have
  no names (`v1, v2, …`): name the columns from the `infile`/Mplus `NAMES` statement.
- **Planned scripts** (book chapter numbers): ch03, ch04, ch05, ch06, ch07, ch08, ch09, ch10,
  ch11 — **9 scripts, about 183 examples**: about 130 ✅, 16 🎲, 37 ⛔ (Windows-only `boost`, R
  `optmatch`, Mplus SEMs, `doseresponse`/`gpscore`, `hodgesl`, and StatsPAI gaps).
- **Out of scope:** the SAS data generation of chapter 3 (the generated files `ch3/sim1_1…5` are
  shipped), graphs (histograms, box plots, `sts graph`), and R-only re-analyses that have no
  Stata counterpart in the Word files (MatchIt `subclass`, `cobalt` tables), except where noted.

## Stata commands the book uses, and their status on this machine

| Book command | Stata 18 reference | Installed? | StatsPAI |
|---|---|---|---|
| `treatreg` | `etregress` (built-in; `treatreg` still runs as an alias) | yes | `sp.etregress(data, y, x, treatment, z, method="mle", cluster=)` |
| `mimstack` + `mim, cat(fit):` | `mi import flong` + `mi estimate:` | `mim` **no** → use `mi` | `sp.mi_estimate` needs a `MICEResult` (gap 6) |
| `psmatch2` (`pscore()`, `caliper()`, `noreplacement descending`, `mahal()`, `llr`, `bw()`, `trim()`) | `psmatch2` (SSC) | yes (`ado/plus/p/psmatch2.ado`, `pstest.ado`) | `sp.psmatch2` (no `descending`, no `trim`, Mahalanobis through `sp.match`) |
| `nnmatch` (Abadie et al. 2004, st0072) | `teffects nnmatch` (built-in) or `net install st0072` | `nnmatch` **no**; `teffects` yes | `sp.match(method="nnmatch", ...)` = `teffects nnmatch` |
| `boost` (Schonlau plugin) | none on macOS (the plugin is `boost64.dll`, Windows only) | no | no equivalent (`sp.ipw(ps_learner=...)` is not the same model) |
| R `optmatch::fullmatch/pairmatch` | none in Stata | — | `sp.full_match`, `sp.optimal_match` (gaps 3–4) |
| `imbalance`, `hodgesl` (Guo 2008, book site) | the same user programs | **no** (not on SSC; check the book site) | `sp.balance_diagnostics` (SMD); no Hodges–Lehmann aligned-rank test |
| `xtreg, mle` / `xtmixed` | `mixed …, ml` | yes | `sp.mixed(..., method="ml")`, `sp.icc` |
| `stset`/`stci, p()`/`sts test, wilcoxon`/`stcox` | built-in | yes | `sp.kaplan_meier(...).quantiles`, `sp.logrank_test` (no Gehan–Wilcoxon, gap 1), `sp.cox(ties="efron", weights=)` |
| `mlogit` | built-in | yes | `sp.mlogit(..., base=)` |
| `gpscore`, `doseresponse` (Bia–Mattei, st0150) | same (SJ) | **no** | `sp.dose_response(method="gps")` (different specification, gap 7) |
| `rbounds` (Gangl) | `rbounds` (SSC) | yes (`ado/plus/r/rbounds.ado`) | `sp.rosenbaum_bounds(..., method="wilcoxon", estimates=True)` |
| `ranksum`, `signrank`, `ttest`, `tab …, chi2`, `estat hettest` | built-in | yes | `sp.ranksum`, `sp.signrank`, `sp.ttest`, `sp.tab`, `sp.estat(fit, "hettest", ...)` |
| `corr2data` | built-in | yes | no StatsPAI function (numpy: whiten, then impose the target correlation) |
| Mplus multi-group / weighted SEM | `sem …, group() ginvariant()`, `sem [pw=]` | built-in | `sp.path_analysis` (lavaan syntax; no groups, no weights — gap 8) |

## Chapter plan

### ch03_selection_scenarios.py — Counterfactual framework, simulated scenarios (Sections 3.3–3.4)

Original: `stata/PSA-Chapter3-text.doc` → txt lines 1–528 SAS (data generation, out of
scope); Stata at 531–653.
Data: `read("ch3/sim1_1")` … `read("ch3/sim1_5")`, 400 × 4 each. The columns `v1..v4` are `y x
ww e`, following the `infile y x ww e` order (line 538). x ∈ {1,2,3,4} in sims 1–2 and
continuous in 3–5.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_3_ols_s1 … _s5 | `regress y ww x`, 5 scenarios | Ch3.txt:543-575 | `sp.regress("y ~ ww + x", d)` | `regress y ww x` | ✅ ×5 |
| ex3_3_nn1_s1 … _s5 | `nnmatch y ww x, tc(att) m(1)` | 541-572 | `sp.match(d, y="y", treat="ww", covariates=["x"], method="nnmatch", estimand="ATT", n_matches=1, metric="ivariance")` | `teffects nnmatch (y x) (ww), atet nneighbor(1) metric(ivariance)` | ✅ ×5 (point; SE see pitfalls) |
| ex3_3_nn4_s1 … _s5 | same with `m(4)` | 542-574 | `n_matches=4` | `nneighbor(4)` | ✅ ×5 |
| ex3_4_strat_s1 … _s5 | `by x: ttest y, by(ww)`. Sims 3–5 use quartile groups `xx` with hard-coded cut points (lines 588-636; strict `<`/`>` leaves a value equal to a cut point in group 0 — keep it) | 577-640 | `sp.ttest(d_k, "y", by="ww")` per stratum | `by xx: ttest y, by(ww)` | ✅ ×5 |
| ex3_3_sas_gen | SAS `ranbin`/`normal`/`proc iml` data generation | 1-528 | — | — | ⛔ SAS; data shipped |

21 examples. Effort S.

### ch04_treatment_effects_model.py — Sample selection and treatment-effects models (Section 4.4)

Originals:

- `stata/PSA-Chapter4-text-Section-4-4-1.docx` (98 lines)
- `…4-4-2.docx` (49)
- `…4-4-3.docx` (24)
- R `r/01_Section4.4.1.Rmd`, `02_…`, `03_…` (`sampleSelection::treatReg`)

Data: `read("ch4/chpt4_1")` (1,407 × 41; rename `bc3_ept`→`external3`, `bc3_ipt`→`internal3`),
`read("ch4/chpt4_2")` (343 × 28), `read("ch4/g3ragg1")` … `g3ragg50` (689 × 40 each).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec4_4_1_etreg_ext | `treatreg external3 black hispanic natam chdage2 chdage3 ra, treat(aodserv = 17 caregiver vars)` (ML) | 4-4-1.txt:19-22 | `sp.etregress(d, "external3", [...], "aodserv", [...], method="mle")` | `etregress external3 …, treat(aodserv = …)` | ✅ |
| sec4_4_1_etreg_int | same for `internal3` | 23-26 | idem | idem | ✅ |
| sec4_4_1_hazard | `hazard(h1)`: nonselection hazard (inverse Mills ratio), first 10 values and summary | 28-33 | compute from the treatment-equation index of the fit (φ/Φ, sign by arm); check whether `sp.etregress` exposes it | `etregress …, hazard(h1)` | ✅ |
| sec4_4_1_ttest | `ttest external3/internal3, by(aodserv)` | 44-45 | `sp.ttest(d, "external3", by="aodserv")` ×2 | `ttest` | ✅ ×2 |
| sec4_4_1_ols_ext / _int | regression control, 23 covariates | 48-56 | `sp.regress` | `regress` | ✅ ×2 |
| sec4_4_1_tab | sample description: 14 `tab x aodserv, row col chi2` after recoding race/age/cgedu/mtype/cgage | 58-97 | `sp.tab(d, x, "aodserv")` | `tab …, chi2` | ✅ (one example, 14 χ²) |
| sec4_4_1_probit_r | R only: probit selection equation `glm(aodserv ~ …, binomial(probit))` | 01_Section4.4.1.Rmd:44 | `sp.probit` | `probit aodserv …` | ✅ |
| sec4_4_2_etreg_cl ×2 | `treatreg … robust cluster(school)` for `icstsc_`, `cccpros_` (change scores) | 4-4-2.txt:22-31 | `sp.etregress(..., cluster="school")` | `etregress …, vce(cluster school)` | ✅ ×2 |
| sec4_4_2_ttest | `ttest icstsc_/cccpros_, by(INTSCH)` | 32-33 | `sp.ttest` | `ttest` | ✅ |
| sec4_4_2_etreg ×2 | same without `robust cluster` | 35-44 | `sp.etregress` | `etregress` | ✅ ×2 |
| sec4_4_3_mi | `mim, cat(fit): treatreg raggrch … , treat(intbl = …) robust cluster(schbl)` over 50 imputations | 4-4-3.txt:17-22 | fit `sp.etregress` per file, combine by Rubin's rules (no public import of external imputations: gap 6; build a `MICEResult` by hand or pool in numpy) | `mi import flong` (append the 50 files with `_mi_m`), `mi estimate, cmdok: etregress …, vce(cluster schbl)` | ✅ |

15 examples. Effort M (sec4_4_3: assemble the flong data set in both languages).

### ch05_matching.py — Propensity score matching (Section 5.8)

The longest chapter: split it into `ch05_matching.py` (5.8.1–5.8.4) and
`ch05b_multilevel_boost.py` (5.8.5–5.8.6) if the notebook gets too long. Both are chapter 5; ids
keep the `sec5_8_k` prefix.

#### 5.8.1 Greedy and Mahalanobis matching; survival outcome

Original: `stata/PSA-Chapter5-text-Section-5-8-1.docx` (1,101 lines);
R `r/04_Section5.8.1.Rmd` (591; MatchIt **with** replacement and `m.order="random"` — not
the Stata design).
Data: `read("ch5/chpt5_1_original")` (2,758 × 38). `read("ch5/chpt5_1")` (2,758 × 41) also has
the authors' fitted `p1 p2 p3`: use them to check the logits. The authors' matched samples are
`read("ch5/post1")` … `post4`, and the survival samples per scheme are `read("ch5/svl_all")`
(2,723 × 44) and `read("ch5/svl_1")` … `svl_12`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec5_8_1_logit1 / 2 / 3 | three logistic PS models (26, 30, 29 regressors) | 5-8-1.txt:18-32 | `sp.logit` | `logit aodserv …` | ✅ ×3 |
| sec5_8_1_bal_pre | 17 `tab x aodserv if p1 != ., chi2 row` | ~35-55 | `sp.tab` | `tab …, chi2` | ✅ |
| sec5_8_1_cal_s1 … (schemes 1, 2, 5, 6, 9, 10) | `psmatch2 aodserv, pscore(logitk) caliper(.25·SD or .1) noreplacement descending` after a **random sort without seed** | 69-305 | `sp.psmatch2(d, treat="aodserv", pscore="logit1", caliper=…, replace=False)` — no `descending` (gap 2) | `psmatch2` on a sort order drawn in Python | ⛔ until gap 2 is settled; then ✅ on a shared sort order. The book's matched samples are `post1–4`/`svl_*` |
| sec5_8_1_mah_s3 … (schemes 3, 4, 7, 8, 11, 12) | `psmatch2 aodserv, mahal(covariates [+ logitk])` 1-NN with replacement after `set seed 1000` + random sort | 69-310 | `sp.match(..., method="nnmatch", metric="mahalanobis", n_matches=1)` or `sp.psmatch2(distance="mahalanobis")` — check which covariance psmatch2's `mahal()` inverts (full sample vs controls) | `psmatch2 …, mahal()` | ✅ (ties aside) |
| sec5_8_1_bal_post | balance after matching on `post1`–`post4` (same 30 χ² tables) | ~312-1000 | `sp.tab` on the saved samples | same | ✅ |
| sec5_8_1_km_all, _km_s1 … _s12 | `stci, by(aodserv) p(15)` (p(10) for scheme 4) on `svl_*` | 1015-1095 | `sp.kaplan_meier(d, "durm", "rrpt", group="aodserv").quantiles` | `stset durm, failure(rrpt==1)`; `stci, by(aodserv) p(15)` | ✅ ×13 |
| sec5_8_1_gehan | `sts test aodserv, wilcoxon` on the 13 samples | 1017-1096 | **no Gehan–Breslow–Wilcoxon test** (`sp.logrank_test(rho=1)` is Peto–Peto) | `sts test aodserv, wilcoxon` | ⛔ (gap 1); report the log-rank (`rho=0` vs `sts test aodserv`) ✅ meanwhile |

#### 5.8.2–5.8.4 Optimal matching, Hodges–Lehmann, difference-score regression

Original: `stata/PSA-Chapter5-text-Sections-5-8-2-to-5-8-4.docx` (358 lines; R optmatch at
~45–105); R `r/05_Section5.8.2_5.8.3_5.8.4.Rmd` (403).
Data:

- `read("ch5/chpt5_2_original")`: 1,003 × 13.
- `read("ch5/chpt5_2ps")`: `kid kuse ps`, the boost score.
- `read("ch5/chpt5_2")`: 1,003 × 19, with the matched-set columns `fm vm1 vm2 vm3 vm4 pm`.
- The R output files `read("ch5/fm")`, `vm1`…`vm4`, `pm`: 1,003 × 2 = `kid, set`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec5_8_2_tab | `tab kuse puse, cell chi2` | 5-8-2.txt:~10 | `sp.tab` | `tab kuse puse, cell chi2` | ✅ |
| sec5_8_2_ranksum | `ranksum x, by(kuse)` for 6 covariates | 13-18 | `sp.ranksum(d, x, "kuse")` | `ranksum` | ✅ |
| sec5_8_2_ttest | `ttest x, by(kuse)` for 6 covariates + `lwss97` | 19-27 | `sp.ttest` | `ttest` | ✅ |
| sec5_8_2_ols | `regress lwss97 … kuse, robust cluster(pcg_id)` | 28 | `sp.regress(..., cluster="pcg_id")` | `regress …, vce(cluster pcg_id)` | ✅ |
| sec5_8_2_boost | Schonlau `boost` propensity scores (`inter(4) shrink(.0005) trainfraction(.8)`) | 31-45 | no equivalent; use the saved `ps` from `chpt5_2ps` | Windows-only plugin | ⛔ |
| sec5_8_2_fm, _vm1 … _vm4, _pm | R `optmatch`: full matching, variable matching (min/max controls 1–4, 2–4, 1.33–5.32, 2–7) and pair matching on **rank(ps)** distances: total and mean distance, `stratumStructure` | ~45-105 | `sp.full_match` (no `min.controls`/`max.controls`: gap 3); `sp.optimal_match` takes covariates + metric, not a user distance matrix (gap 4) | no Stata command | ⛔ ×6 vs Stata; compare with the saved R sets `ch5/fm` … `pm` |
| sec5_8_2_imbal | Guo's `imbalance`: covariate imbalance (Cohen's d, before `dx` and after `dxm`) for 6 covariates × 6 matched designs, from the **saved** sets in `chpt5_2` | 197-262 | `sp.balance_diagnostics` gives SMDs. `imbalance` (Haviland et al.) uses a within-set weighted difference: `05_…Rmd:160-214` re-implements it in R (`imbalance()`, Table 5.10) — use that as the formula, compute it in both languages, and say so | Stata hand computation (`imbalance.ado` not installed) | ✅ hand-computed both sides |
| sec5_8_3_hl | `hodgesl chpt5_2_new lwss97 fm_s kuse`: Hodges–Lehmann aligned-rank test after full matching | 295-300 | **no StatsPAI function** (gap 5); `05_…Rmd:245-330` is an R port of Guo's `hodgesl` (version 8.2) to follow | `hodgesl` not installed; a Stata hand computation following the same steps is possible | ⛔ (or ✅ hand-computed both sides if the agent ports the R function) |
| sec5_8_4_diffreg | pair-matched difference scores (`pm`): `regress y male black age97 pcged97 mratio96, robust cluster(pcg_id)` | 305-350 | build pairs from `pm`, `sp.regress(..., cluster="pcg_id")` | do-file lines | ✅ |

#### 5.8.5 Multilevel data (two outcomes: `cccpros57`, `cccragg24`)

Original: `stata/PSA-Chapter5-text-Section-5-8-5.docx` (360 lines; the second outcome repeats
from ~line 180); R `r/06_Section5.8.5.Rmd` (360).
Data: `read("ch5/cccpros57")` (554 × 23), `read("ch5/cccragg24")`; post-matching samples
`read("ch5/post1")`/`post2` (198 × 26). Check the `post*` names: ch5 `post1–4` serve both
5.8.1 and 5.8.5 in the authors' folders, so confirm by columns which outcome each belongs to.

| Example id (×2 outcomes: `_pros`, `_ragg`) | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec5_8_5_logit_sgl | single-level PS logit (11 covariates) | 5-8-5.txt:16 | `sp.logit` | `logit` | ✅ |
| sec5_8_5_logit_sch | school-level PS logit on one row per school (`schbl`) | ~20-25 | `sp.logit` | `logit` | ✅ |
| sec5_8_5_bal_pre | t tests and χ² by `intschb` | 29-40 | `sp.ttest`, `sp.tab` | same | ✅ |
| sec5_8_5_psm_sgl / _sch | `psmatch2 intschb, pscore(ps) caliper(.25·SD) noreplacement descending` after `set seed 1000` + random sort | 49-60, ~95 | `sp.psmatch2(replace=False)` (gap 2) | `psmatch2` | ⛔ until gap 2; use the saved `post1/post2` downstream |
| sec5_8_5_bal_post | same balance tests on the matched samples | ~70-90, ~120-140 | idem | idem | ✅ |
| sec5_8_5_icc | `xtreg y, i(schbl) mle` / `i(mset) mle` on original and matched samples: five ICCs | 151-160 | `sp.mixed(d, y, [], "schbl", method="ml")` + `sp.icc` | `mixed y \|\| schbl:, ml` + `estat icc` | ✅ |
| sec5_8_5_mixed ×3 | `xtmixed y intschb + 10 covariates \|\| schbl:, ml` on the original and two matched samples | 166-172 | `sp.mixed(..., method="ml")` | `mixed …, ml` | ✅ ×3 |
| sec5_8_5_ccrem | cross-classified random effects `\|\| _all: R.schbl \|\| _all: R.mset`, EM only | ~176-180 | **crossed random effects not supported** (`sp.mixed` groups are nested; gap 9) | `mixed … \|\| _all: R.schbl \|\| _all: R.mset, ml` | ⛔ |

#### 5.8.6 Boosting (Rand `gbm` vs Stata `boost`) and pair matching

Original: `stata/PSA-Chapter5-text-Section-5-8-6.docx` (274 lines; R at 44–76);
R `r/07_Section5.8.6.Rmd` (125).
Data: `read("ch5/g3aca1_")` (603 × 43, includes the authors' `ps` from twang/gbm and `psb` from
boost), `read("ch5/gbm_pm")`, `read("ch5/boost_pm")` (`id, set`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec5_8_6_boost | Stata `boost` score `psb` vs gbm `ps` (summaries, histograms) | 5-8-6.txt:12-40 | none; summarize the saved columns | Windows plugin | ⛔ (summaries of saved scores ✅ trivially) |
| sec5_8_6_pm_gbm / _pm_boost | R `pairmatch` on rank distances | 44-76 | `sp.optimal_match` (gap 4) | none | ⛔ ×2 (compare with the saved sets) |
| sec5_8_6_imbal | `imbalance` for 9 covariates × 2 matched designs (saved sets) | 130-147 | as in sec5_8_2_imbal | hand computation | ✅ |
| sec5_8_6_diffreg ×2 | difference-score regressions (gbm pairs, boost pairs) | 150-272 | `sp.regress` | `regress` | ✅ ×2 |

Chapter 5 total: about 72 examples (48 ✅, 24 ⛔). Effort L.

### ch06_subclassification.py — Propensity score subclassification (Section 6.5)

Originals:

- `stata/PSA-Chapter6-text-Section-6-5-2.docx` (287 lines).
- `…6-5-3.doc` (98; **Mplus** `pss_a/b/c.inp`).
- R `r/08_Section6.5.2.Rmd` (222; also `MatchIt` subclass and `PSweight`).

Data:

- `read("ch6/sur_subclass")`: 2,723 × 40. `sur_subclass1` (with `ps3`) and `sur_subclass2`
  (the trimmed sample) are files the code saves; the module has `sur_subclass1`.
- `read("ch6/sam601_group")`: 601 × 8. Columns `kid_id kuse pcg_adc lw pc cal ap group`, from
  the Mplus `NAMES` statement.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec6_5_2_logit | PS model 3 (`ps3`) | 6-5-2.txt:15 | `sp.logit` | `logit` | ✅ |
| sec6_5_2_nd | normalized differences `(x̄1−x̄0)/sqrt(s1²+s0²)` for 29 covariates (program `nd`) | 23-71 | pandas (`sp.balance_diagnostics` uses a different SD denominator — use it only as a cross-check) | the program itself | ✅ |
| sec6_5_2_chi2 | 16 χ² balance tables (program `check_blc`) | 81-95 | `sp.tab` | same | ✅ |
| sec6_5_2_quint | quintiles of `ps3` (`collapse (p20) …`) and the 5 subclasses | 98-130 | Stata's `collapse (pNN)` percentile definition (= `_pctile`, averaged inverted CDF) — use `numpy.percentile(method="averaged_inverted_cdf")` and check | `collapse (p20)` | ✅ |
| sec6_5_2_bal_sub | χ² balance within each of the 5 subclasses | 135-141 | `sp.tab` | same | ✅ |
| sec6_5_2_crump | program `overlap`: Crump et al. cutoff search over α = .001…, then trimming at [.079, .921] (1,978 obs deleted) | 143-175 | `sp.trimming(d, "aodserv", covs, method="crump", ps=d.ps3)` and the authors' grid loop | the program | ✅ (cutoff and N) |
| sec6_5_2_quint_trim | quintiles and balance after trimming | 195-241 | same | same | ✅ |
| sec6_5_2_cox_s1 … _s5 | `stcox aodserv + 15 covariates, nohr efron` per trimmed subclass | 246-270 | `sp.cox(..., ties="efron", hazard_ratio=False)` | `stcox …, nohr efron` | ✅ ×5 |
| sec6_5_2_cox_agg | aggregated effect 0.37513 (HR 2.647, p .0575) — weighted average of the 5 coefficients | 272-276 | numpy (weights as in the book) | `display` lines | ✅ |
| sec6_5_2_cox_full | `stcox` on the whole sample | 278-282 | `sp.cox` | `stcox` | ✅ |
| sec6_5_2_matchit_sub | R only: `matchit(method="subclass", subclass=5)` | 08_…Rmd:219 | `sp.match(method="stratify", n_strata=5)` (not the same algorithm) | — | ⛔ R only |
| sec6_5_3_pss_a / _b / _c | Mplus multi-group SEM over 5 PS strata: latent `aa BY lw pc cal ap`, `aa ON kuse pcg_adc`, `kuse ON pcg_adc`, residual covariances; B/C constrain γ/β across groups | 6-5-3.txt:3-88 | `sp.path_analysis` has **no multi-group option** (gap 8) | `sem (aa -> lw pc cal ap) (aa <- kuse pcg_adc) (kuse <- pcg_adc), group(group) …` | ⛔ ×3 (Stata `sem` can do it) |

18 examples (14 ✅, 4 ⛔). Effort M.

### ch07_weighting.py — Propensity score weighting (Section 7.3)

Originals:

- `stata/PSA-Chapter7-Section-7-3-1.docx` (43 lines).
- `…7-3-2.docx` (142).
- `…7-3-3.doc` (48; Mplus).
- R `r/09_Section7.3.1.Rmd`, `10_Section7.3.2.Rmd` (WeightIt).

Data:

- `read("ch7/chpt5_2_original")`, merged with `read("ch7/chpt5_2ps")` on `kid` to get `ps`.
- `read("ch7/survival")`: 2,723 × 40.
- `read("ch7/sam601")`: 601 × 9, `kid_id kuse pcg_adc ate_w att_w lw pc cal ap`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec7_3_1_w | ATE weights 1/ps, 1/(1−ps); ATT weights 1, ps/(1−ps) | 7-3-1.txt:19-23 | pandas | `gen` | ✅ |
| sec7_3_1_psw_ate / _att | `regress lwss97 … kuse [pweight=w], robust cluster(pcg_id)` | 27-28 | `sp.regress(..., weights="ate_w", cluster="pcg_id")` (aweights; with cluster-robust SEs the coefficients and SEs equal Stata's pweights — check once) | `regress … [pw=ate_w], vce(cluster pcg_id)` | ✅ ×2 |
| sec7_3_1_bal | 10 weighted balance models: `logistic male/black kuse [pw]`, `regress age97/pcged97/mratio96 kuse [pw]` | 31-40 | `sp.logit(..., weights=, cluster=)`, `sp.regress(...)` — check that `sp.logit(weights=)` gives pweight-robust SEs | same | ✅ |
| sec7_3_2_logit | PS model 3 on `survival` | 7-3-2.txt:16 | `sp.logit` | `logit` | ✅ |
| sec7_3_2_cox_unw | `stcox aodserv + 15 covs, robust` | 31 | `sp.cox(..., robust="robust")` | `stcox …, vce(robust)` | ✅ |
| sec7_3_2_cox_ate / _att | `stset durm [pw=w]` + `stcox` | 35-41 | `sp.cox(..., weights="ate_w")` — check `weights_as` for pweights (robust SE) | `stset … [pw=ate_w]`, `stcox …` | ✅ ×2 |
| sec7_3_2_bal | weighted balance logits for 16 covariates (programs `balance1`, `balance_2`, `balance_3`) | 47-137 | `sp.logit(weights=)` | `logistic … [pw]` | ✅ |
| sec7_3_3_psw_ate / _att | Mplus SEM with `WEIGHT IS ate_w/att_w`, `ESTIMATOR=MLR` | 7-3-3.txt:3-44 | **`sp.path_analysis` has no weights** (gap 8) | `sem … [pw=ate_w]` (robust SEs; MLR ≈ `vce(robust)`) | ⛔ ×2 |

About 11 examples (9 ✅, 2 ⛔). Effort S–M.

### ch08_matching_estimators.py — Matching estimators (Section 8.4)

Originals: `stata/PSA-Chapter8-text-Section-8-4-1.docx` (54 lines), `…8-4-2.docx` (1,281);
R `r/11_Section8.4.1.Rmd` (Matching::Match), `12_Section8.4.2.Rmd`.
Data: `read("ch8/cds_pcss97")` (606 × 11). For 8.4.2, `read("ch8/g4aca1")` … — 14 families
(`g4aca g4agg g4emrg g4int g4pros g4ragg g4scom` and the `g5` set) × 50 imputations (413 × 47
for `g4aca1`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec8_4_1_ols | `regress pcss97 kuse male black age97 pcged97 mratio96 pcg_adc` | 8-4-1.txt:17 | `sp.regress` | `regress` | ✅ |
| sec8_4_1_hettest | `estat hettest <var>` for 7 regressors (normal version, one variable each) | 18-24 | `sp.estat(fit, "hettest", variables=[v], version="normal")` (check the argument names) | `estat hettest kuse` … | ✅ |
| sec8_4_1_sate / _pate / _satt / _patt / _satc / _patc | `nnmatch … m(4) tc(ate/att/atc) [population] bias(bias) robust(4)` | 29-49 | `sp.match(method="nnmatch", estimand=…, n_matches=4, bias_adjust=True, vce="robust", vce_nn=4, metric="ivariance")` — no sample-vs-population switch (gap 10) | `teffects nnmatch (pcss97 covs) (kuse), ate/atet/atnt nneighbor(4) biasadj(covs) vce(robust, nn(4)) metric(ivariance)`; for the sample-SE variants install `nnmatch` (`net install st0072`) | ✅ ×6 points; SEs: population ✅, sample ✅ only with `nnmatch` installed |
| sec8_4_2_n | sample sizes and dosage groups (`g4adq`, `g4hi`, `g5adq`, `g5hi` from `mcmin`) per outcome and imputation | 8-4-2.txt:25-90 | pandas | the programs | ✅ |
| sec8_4_2_mi_nn | `nnmatch` of each change score on intervention / dosage groups in every imputation, combined (program `post_match_agg345`: Rubin's rules) — Table 8.7 | 92-1204 | loop `sp.match(method="nnmatch")` over 50 files, Rubin's rules (gap 6) | loop `teffects nnmatch`, combine in Mata (the authors' aggregation), or `mi estimate` if it accepts `teffects` (check) | ✅ (one table, L) |

About 10 examples. Effort M (8.4.1) + L (8.4.2: 700 files).

### ch09_kernel_matching_did.py — Kernel-based matching (Section 9.4)

Originals: `stata/PSA-Chapter9-text-Section-9-4-1.docx` (163 lines), `…9-4-2.docx` (25). No R
version.
Data: `read("ch9/ch9data1")` (1,407 × 36), `read("ch9/cds_pcss97")` (606 × 11).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec9_4_1_logit | PS logit (28 covariates); `logit = log((1−p)/p)`; change scores `extern intern total` | 9-4-1.txt:17-33 | `sp.logit` | `logit` | ✅ |
| sec9_4_1_bw06 / _bw01 / _bw05 / _bw8 | `psmatch2 aodserv, outcome(y) pscore(logit) llr [bw()]` for 3 outcomes, bandwidths .06 (default), .01, .05, .8 — Table 9.2 | 38-104 | `sp.psmatch2(d, treat="aodserv", outcome=y, pscore="logit", method="llr", bwidth=…, llr_stata_compat=True)` | `psmatch2 …, llr bw()` | ✅ ×4 (3 outcomes each) |
| sec9_4_1_trim2 / _trim5 / _trim10 | same with `trim(2/5/10)` | 109-158 | **`sp.psmatch2` has no `trim`** (gap 2) | `psmatch2 …, llr trim()` | ⛔ ×3 |
| sec9_4_1_bs | `bs "psmatch2 …" "r(att)"` bootstrap SEs (old `bs` syntax, default 50 reps, `set seed 1000`) | 39-158 | `sp.psmatch2(se="bootstrap", bootstrap_reps=50, bootstrap_seed=…)` | `bootstrap r(att), reps(50) seed(1000): psmatch2 …` | 🎲 PARITY_MC |
| sec9_4_2_llr | one-point data: `psmatch2 kuse, outcome(pcss97) pscore(logit) llr` — Table 9.3 | 9-4-2.txt:16-22 | idem | idem | ✅ |
| sec9_4_2_bs | its bootstrap SE | 23 | idem | idem | 🎲 |

11 examples (6 ✅, 3 ⛔, 2 🎲). Effort S–M. Note that `logit` here is **minus** the usual logit
(see pitfalls).

### ch10_dose_gps.py — Propensity score analysis with multiple doses (Sections 10.5–10.6)

Originals: `stata/PSA-Chapter10-text-Section-10-5.docx` (28 lines), `…10-6-1.docx` (45),
`…10-6-2.docx` (119); R `r/13_Section10.6.1.Rmd` (nnet::multinom).
Data: `read("ch10/lotterydataset")` (237 × 15), `read("ch10/chpt10")` (1,003 × 20).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec10_5_lottery | Hirano–Imbens `doseresponse` on the lottery data: ln-transformed prize, quadratic in T and GPS, interaction, `tpoints` 10…100, 100 bootstrap reps | 10-5.txt:11-26 | `sp.dose_response(method="gps")` — different specification (gap 7) | `doseresponse` (st0150) **not installed** | ⛔ |
| sec10_6_1_mlogit | `mlogit kadc_ds pcg_adc age97 mratio96 pcged97 black, baseoutcome(2)` and predicted probabilities | 10-6-1.txt:12-25 | `sp.mlogit("kadc_ds ~ …", d, base=2)` (check that `base` is the outcome value) | `mlogit …, baseoutcome(2)` | ✅ |
| sec10_6_1_w | GPS weights `1/prob_k` | 26-30 | pandas | `gen` | ✅ |
| sec10_6_1_ols / _ols_w | `regress lwss97 … kadc_ds0 kadc_ds1, robust cluster(pcg_id)`, unweighted and `[pw=dose_w]` | 39-42 | `sp.regress(..., cluster="pcg_id"[, weights="dose_w"])` | `regress` | ✅ ×2 |
| sec10_6_2_gpscore | `gpscore` with `t_transf(lnskew0)`, `test(Bayes_factor)`, 3 cut points: balance of the GPS | 10-6-2.txt:15-30, 60-70 | **no StatsPAI function** for the GPS balance test | `gpscore` not installed | ⛔ |
| sec10_6_2_dose | `doseresponse` on `k_adc > 0` | 35-50 | as sec10_5 | not installed | ⛔ |
| sec10_6_2_ttest | unadjusted t tests of covariates across the three dose groups (program `unadjust`) | 76-119 | `sp.ttest` | `ttest` | ✅ |

8 examples (5 ✅, 3 ⛔). If the user installs st0150 (`net install st0150_2`, check the
current version), sec10_5 and sec10_6_2 can become Stata-checkable, but only if StatsPAI gets a
Hirano–Imbens specification matching `doseresponse`. Effort S (✅ part).

### ch11_selection_bias_sensitivity.py — Selection bias and sensitivity analysis (Sections 11.2, 11.5)

Originals: `stata/PSA-Chapter11-text-Section-11-2.docx` (1,534 lines), `…11-5.docx` (57);
R `r/14_Section11.5.1_11.5.2.Rmd` (66; `rbounds::psens/hlsens` — "the direction of some results
… may need to be reversed").
Data: Section 11.2 simulates (corr2data); `read("ch11/rbtest")` (33 × 2: `strat dlead`);
`read("ch11/chpt5_2")` (1,003 × 20).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec11_2_m1_1, _m1_2, _m1_2_1, _m1_3, _m1_3_1, _m1_4, _m1_5, _m1_6, _m2_1 … _m2_6 (14) | Monte Carlo, 10,000 reps × n=500. `corr2data x1 x2 x3 z u` with fixed correlations/means/SDs, then OLS, PSM (`psmatch2 … noreplacement descending caliper(.086)`), `treatreg`, `nnmatch m(4) tc(ate/att) bias robust(4)`, PSW, PSS, with and without z. Selection on observables (1.x) and unobservables (2.x); means, variances and MSE of the estimates | 11-2.txt:3-1534 | numpy (`corr2data` equivalent: draw, then whiten and rescale to the exact sample moments), `sp.regress`, `sp.psmatch2`, `sp.etregress`, `sp.match(method="nnmatch")`; reduce reps (e.g. 500) in the notebook | — | 🎲 PARITY_MC ×14 (Python only; Stata `set seed 1000` + `uniform()` cannot be shared) |
| sec11_5_1_rb | `rbounds dlead, gamma(1(1)4 4.25 5 6)` | 11-5.txt:10-12 | `sp.rosenbaum_bounds(treated=d.dlead, control=np.zeros(33), method="wilcoxon", gamma_grid=[…], estimates=True)` (rbounds takes the paired differences) | `rbounds dlead, gamma(…)` | ✅ |
| sec11_5_2_rb | pair-matched difference scores of `lwss97` (pairs `pm`): `rbounds y, gamma(1 1.3 1.42 … 2)` | 30-44 | same | `rbounds` | ✅ |
| sec11_5_2_signrank | `signrank y1 = y0` (z = −4.191) | 46-49 | `sp.signrank(d, "y1", other="y0")` | `signrank y1 = y0` | ✅ |

17 examples (3 ✅, 14 🎲). Effort L for the Monte Carlo (14 programs), S for 11.5.

## Book-specific pitfalls

- **Old Stata syntax everywhere.** The Word files were written for Stata 10–12. Translate it
  to Stata 18:
  - `treatreg` → `etregress`
  - `xtmixed` → `mixed`
  - `xtreg y, i(g) mle` → `mixed y || g:, ml`
  - `bs "cmd" "exp"` → `bootstrap exp, reps(50): cmd`; the old `bs` default is 50 reps.
  - `merge id using f` → `merge 1:1 id using f`
  - `uniform()` → `runiform()`
  - `set memory` → drop it.
  - `mim`/`mimstack` → `mi import`/`mi estimate`.
  - Paths are Windows `D:\…` and `C:\tmp`: replace them with the data module's cache files and
    `tempfile`s.
- **`logit = log((1−p)/p)` is the negative logit.** Used in 5.8.1, 9.4.1 and 9.4.2. Distances
  and calipers are unaffected, but **`descending` then sorts by ascending p**, and the
  bandwidths of `llr` apply to this scale. Keep the authors' definition.
- **Random sort orders.** Schemes 1, 2, 5, 6, 9 and 10 of 5.8.1 sort by `uniform()` with no
  seed; the others use `set seed 1000` (Stata's RNG). `psmatch2 noreplacement` depends on that
  order. Draw the order in Python, save it, and `sort` on it in Stata. The book's matched
  samples are shipped (`post*`, `svl_*`, `chpt5_2` set columns): use them for every downstream
  table.
- **psmatch2 defaults.** Without `logit`, psmatch2 fits a **probit** when it estimates the
  score. Here the score is always passed in `pscore()`, so this matters only for 11.2's
  `psmatch2 ww, … logit`.
- **nnmatch vs teffects nnmatch.** `nnmatch`'s default metric is the inverse **variance**
  (diagonal), while `teffects nnmatch` defaults to Mahalanobis: pass `metric(ivariance)` /
  `metric="ivariance"`. `nnmatch`'s `robust(4)` is `vce(robust, nn(4))`; `bias(bias)` is
  `biasadj(<covariates>)`. `population` changes only the SE. `teffects` has no
  "sample" SE, so for SATE/SATT/SATC install `nnmatch` (st0072) or document the difference.
- **R versions differ from the Stata syntax.**
  - `04_Section5.8.1.Rmd` matches **with replacement** in random order, and MatchIt's caliper
    is in SD units ("unlike Stata", line 115).
  - `06_…Rmd` uses `lmer` (no EM) instead of `xtmixed, emonly`.
  - `14_…Rmd` says `psens` directions may be reversed.
  - Compare StatsPAI with Stata, not with these Rmd outputs.
- **Data that the code creates.** `chpt5_1` (with `p1–p3`), `chpt5_2` (with the set columns),
  `sur_subclass1/2`, `post1–4` and `svl_1–12` are intermediate files that the module already
  ships. Recompute them where possible, and use the shipped ones as the authors' versions.
  `chpt5_2(original).dta`, which `05_…Rmd` reads, is `ch5/chpt5_2_original`.
- **`ch5/chpt5_2` has `ps2` but not `ps`.** `ch11/chpt5_2` and `ch10/chpt10` have both. The boost
  score is `ch5/chpt5_2ps` (`kid kuse ps`).
- **Unnamed text files:** `ch3/sim1_*` (`y x ww e`), `ch6/sam601_group` (`kid_id kuse pcg_adc
  lw pc cal ap group`), `ch7/sam601` (`kid_id kuse pcg_adc ate_w att_w lw pc cal ap`).
- **Percentiles:** `collapse (p20)` and `pctile` use Stata's definition; match it explicitly in
  numpy.
- **Weights:** `sp.regress` weights are aweights. With cluster-robust SEs they reproduce Stata
  `[pw=]`, but check once. For `sp.logit`/`sp.cox` weights, check `weights_as` against `[pw=]`.
- **User programs not installed:** `hodgesl`, `imbalance` (Guo), `gpscore`, `doseresponse`
  (st0150), `nnmatch` (st0072), `mim`, and `boost` (Windows DLL). The do-files must not depend
  on them, or must `capture which` and skip.
- **Long runs:** 11.2 is 14 × 10,000 Stata replications with `psmatch2`/`treatreg`/`nnmatch`
  (hours) — do not run it in Stata. 8.4.2 is 700 `nnmatch` fits (minutes).

## StatsPAI gaps found while planning

1. **No Gehan–Breslow–Wilcoxon test** (Stata `sts test, wilcoxon`). `sp.logrank_test(rho=1)` is
   Peto–Peto.
2. **`sp.psmatch2` lacks `descending` and `trim()`.** Also unchecked: whether `replace=False`
   processes treated units in data order, as psmatch2 `noreplacement` does.
3. **`sp.full_match` has no `min_controls`/`max_controls`** (optmatch variable matching).
4. **`sp.optimal_match` takes covariates + metric only, not a user distance matrix** (the book
   matches on rank(ps) distances); `full_match_sets(cost)` is internal.
5. **No Hodges–Lehmann aligned-rank test for full-matched sets** (Guo's `hodgesl`).
6. **No public way to pool estimates over externally imputed data sets.** `sp.mi_estimate` needs
   a `MICEResult`; an `mi import`-style constructor from a list of DataFrames is missing.
7. **`sp.dose_response(method="gps")` does not reproduce Hirano–Imbens `doseresponse`/`gpscore`**:
   no `t_transf`, `reg_type_t/gps`, `cutpoints` balance test or Bayes factor.
8. **`sp.path_analysis` has no multi-group (`group=`, equality constraints across groups) and no
   sampling weights / MLR.**
9. **`sp.mixed` has no crossed random effects** (`|| _all: R.a || _all: R.b`).
10. **`sp.match(method="nnmatch")` has no sample-vs-population variance switch** (nnmatch
    `population`).
11. **No `corr2data` equivalent** (data with exact sample moments) — minor.

## Suggested order

1. ch03 (S): five small data sets, regress/nnmatch/ttest; settle the `metric="ivariance"` point.
2. ch04 (M): `etregress` is pinned against Stata in StatsPAI; the MI part needs the flong
   assembly.
3. ch07 (S–M) and ch10 ✅ part (S): weights, Cox, mlogit.
4. ch08.4.1 (M), then ch09 (S–M): nnmatch and psmatch2 llr.
5. ch06 (M): subclassification, Cox per stratum, Crump trimming.
6. ch05 (L): many tables; build helpers for χ² balance and "matched-set → difference scores"
   first; skip the ⛔ rows until gaps 1–5 are settled.
7. ch11 (11.5 S; 11.2 L, Python-only Monte Carlo) and ch08.4.2 (L) last.
