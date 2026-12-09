# Porting plan: Murnane and Willett, *Methods Matter*

Status: **done** (2026-12-08; refreshed with StatsPAI 1.48.0 on 2026-12-09): 188 ✅ · 0 ⚠️ · 0 ❌
of 188 results (the intercept-only `sp.panel(method="re")` and `sp.lincom` after `sp.svyglm`, which
failed in 1.47.0, work in 1.48.0). Departures from this plan: `atts`'s bootstrap standard errors are compared exactly on 50
resamples drawn by NumPy and shared with Stata (not 🎲); `attnd` is reproduced exactly (its random draw
only breaks ties between equally good forward and backward matches, and there are none);
`attk` is not on the page; the per-cell t tests of 12 cells are compared as per-cell regression slopes;
ex8_5 and the `first##larger` refit are dropped (same numbers). The port covers UCLA OARC's Stata examples for chapters 4 and 7–12:
randomized experiments (t tests, OLS, random-intercept models), survey-weighted
difference-in-differences, regression discontinuity by windows, IV and 3SLS, and propensity-score
stratification, matching and weighting.

## Scope

- Book's code: the book publishes none. `original/stata/ch04.txt` … `ch12.txt` (4,602 lines) are
  UCLA's example pages saved as text: **commands followed by their Stata output**. The output is
  the reference for what the port must produce (and a free check of the Stata reference run).
  `original/sas/` repeats chapters 4 and 7–11 in SAS; use it only to recover commands damaged in
  the Stata pages (see pitfalls).
- Data module: `mwm_data.py` — 7 data sets, one per chapter: `read("ch4_nyvoucher")` (521 × 4),
  `ch7_sfa` (2,334 × 6), `ch8_dynarski` (3,986 × 8), `ch9_angrist` (2,019 × 4), `ch10_dee`
  (9,227 × 8), `ch11_colombia_voucher` (1,171 × 6), `ch12_catholic` (5,671 × 25). The UCLA pages
  read the data from `stats.idre.ucla.edu` URLs that no longer resolve; the Stata reference must
  read the CSV/`.dta` from the module's cache instead.
- Planned scripts: 7 (ch04, ch07–ch12), about 105 examples, about 90 checkable against Stata,
  4 🎲 (bootstrap SEs of `atts`/`attk`), the rest descriptive.
- Out of scope: chapters 1–3, 5–6, 13–14 (no data or code published); graphs (box plots,
  histograms, scatter plots); `statsby` result files (`CathSlopes3/4`, `pickdat3`) except the
  numbers they hold.

## Chapter plan

### ch04_vouchers.py — Randomized experiment: New York Scholarship Program

Original: `original/stata/ch04.txt` (64 lines). Data: `read("ch4_nyvoucher")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_sum | means/SDs of `voucher pre_ach post_ach` | ch04.txt:3 | pandas `.describe()` | `summarize`; `psc` r(mean) r(sd) | ✅ |
| ex4_2_ttest | t test of `post_ach` by `voucher` | 12 | `sp.ttest(d, "post_ach", by="voucher")` | `ttest post_ach, by(voucher)` (export `r(t)`) | ✅ |
| ex4_3 | OLS `post_ach ~ voucher` | 32 | `sp.regress("post_ach ~ voucher", d)` | `regress post_ach voucher` | ✅ |
| ex4_4 | + `pre_ach` | 49 | idem | idem | ✅ |

4 results. Effort S.

### ch07_sfa.py — Cluster-randomized experiment: Success for All

Original: `original/stata/ch07.txt` (334 lines). Data: `read("ch7_sfa")` (students `stuid` in
41 schools `schid`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_sum | `sum wattack, detail`; by `sfa` | ch07.txt:3, 82 | pandas (percentiles: use Stata's definition, `np.percentile(..., method="inverted_cdf")` style — check) | `summarize, detail` | ✅ |
| ex7_2_null | random-intercept model, no predictors | 127 | `sp.panel(d, "wattack ~ 1", entity="schid", time=<row id>, method="re")` — check that `sp.panel` accepts a cross-sectional cluster with no time variable, and that its RE is Swamy–Arora GLS like `xtreg, re` | `xtreg wattack, i(schid)` (re is the default) | ✅ (coefficients, SEs, σ_u, σ_e, ρ) |
| ex7_3 | + `sfa` | 158 | idem | `xtreg wattack sfa, i(schid)` | ✅ |
| ex7_4 | + `sch_ppvt` | 190 | idem | idem | ✅ |
| ex7_5 | + school mean of `ppvt` (`schavgppvt`) | 223-225 | idem | idem | ✅ |
| ex7_6 | + `ppvt` grand-mean centred (90.4006) | 250-258 | idem | idem | ✅ |
| ex7_7 | + `ppvt` school-centred and `schavgppvt` grand-centred | 283-286 | idem | idem | ✅ |
| ex7_8 | `sfa` + `schavgppvt_devgm` | 312 | idem | idem | ✅ |

About 10 results. Effort S–M (RE estimator conventions).

Note: the centring constant 90.4006 is the printed mean of `ppvt`; compute it from the data
(`d.ppvt.mean()`) and check it rounds to the printed value instead of hard-coding it — but use
exactly what the Stata reference uses on both sides.

### ch08_dynarski.py — Natural experiment, DiD with survey weights

Original: `original/stata/ch08.txt` (207 lines). Data: `read("ch8_dynarski")`;
design `svyset [pw=wt88], psu(hhid)` (no strata).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1 | `svy: mean coll` | ch08.txt:13 | `sp.svydesign(data=d, weights="wt88", cluster="hhid")` → `statspai.survey.svymean("coll", design)` | `svy: mean coll` | ✅ |
| ex8_2 | `svy: mean coll, over(fatherdec offer)` (4 cells) | 40 | `svymean` with `subpop=` per cell (Stata's `over()` = subpopulation estimation) | idem | ✅ |
| ex8_3_f1, ex8_3_f0 | `svy if fatherdec==1: regress coll offer` and `==0` | 67, 98, 118 | `statspai.survey.svyglm("coll ~ offer", design_on_subset)` — **`svy if` drops the other rows before computing the design**, it is not `subpop()`; build the design on the subset | idem | ✅ |
| ex8_4 | DiD `coll ~ offer + fatherdec + offerxfatherdec` (svy) | 138 | `svyglm` | `svy: regress coll offer fatherdec offerxfatherdec` | ✅ |
| ex8_4_lincom | `lincom offer + offerxfatherdec` | 161 | `sp.lincom(res, "offer + offerxfatherdec")` — check that it works on a `SurveyResult` (design df) | `lincom` | ✅ |
| ex8_5 | the same with factor notation `offer##fatherdec` | 171, 199 | same numbers as ex8_4 — keep one id, or check that term names map | idem | ✅ |

`offerxfatherdec` is not in the data: create it as `offer*fatherdec` (the `gen` line is missing
from the page). The `recode offer (0=1)(1=0), gen(post)` line only serves a graph.

About 10 results. Effort M (survey design degrees of freedom: `svy` uses #PSU − 1).

### ch09_class_size.py — Regression discontinuity: Maimonides' rule (Angrist–Lavy)

Original: `original/stata/ch09.txt` (351 lines). Data: `read("ch9_angrist")` (classes; `size` =
enrollment, cut-off 41).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_sum | summary of `read size intended_classize observed_classize` | ch09.txt:3 | pandas | `summarize` | ✅ |
| ex9_2_ttest | `ttest read if size==40 \| size==41, by(small)` | 40-46 | `sp.ttest` | idem | ✅ |
| ex9_3_tab | `tabstat read` by four groups (sizes 38–41) | 66-72 | pandas groupby (count, mean, var) | `tabstat` / `summarize` by group | ✅ |
| ex9_4 | DiD-style regression `read ~ first + larger + first_by_larger` on sizes 38–41 | 91-101 (and `first##larger`, 120) | `sp.regress` | `regress read first larger first_by_larger` | ✅ |
| ex9_5_w<lo>_<hi> | RD by OLS `read ~ csize + small` in windows around 41: 36–41, 36–46, 35–47, 34–48, 33–49, 32–50, 31–51, 30–52, 29–53 | 157-340 | `sp.regress("read ~ csize + small", d_win)` | `regress read csize small if size>=lo & size<=hi` | ✅ (9–11 results) |
| ex9_6_rdrobust (optional) | modern local-linear RD at 41 | — | `sp.rdrobust(d, "read", "size", c=41)` | `rdrobust read size, c(41)` (installed) | ✅ |

About 16 results. Effort S.

**Window bounds were lost in the saved page** (see pitfalls); they were recovered from the
printed N of each regression: N = 75 → sizes 36–41, 180 → 36–46, 221 → 35–47, 259 → 34–48,
288 → 33–49, 315 → 32–50, 352 → 31–51, 385 → 30–52, 423 → 29–53. Two regressions (lines 183 and
217 of the page) repeat the 36–41 and 36–46 windows (lines 200 and 217 print N = 75 and 180
again): check against the SAS page (`sas/ch09.txt`, `where` lines) which variant each is.

### ch10_dee.py — Instrumental variables: college and civic participation (Dee)

Original: `original/stata/ch10.txt` (667 lines). Data: `read("ch10_dee")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_1_sum, ex10_1_ttest_* | summaries; one-sample t tests `register==0`, `college==0`, `distance==0` | ch10.txt:3-51, 132-150 | pandas; `sp.ttest(d, "register", mu=0)` | `ttest register == 0` | ✅ |
| ex10_2_tab | `tabulate register college, chi2` | 66 | `sp.tab(d, "register", "college", test=True)` | `tabulate ..., chi2` (export `r(chi2)`) | ✅ |
| ex10_3_corr | `pwcorr`, `correlate, covariance` | 95-106, 165-179 | pandas | `correlate` (r(rho), r(cov_12)) | ✅ |
| ex10_4_ols | `register ~ college` | 115 | `sp.regress` | `regress` | ✅ |
| ex10_5_iv | 2SLS `register` on `college` instrumented by `distance`; first stage | 192 | `sp.ivreg("register ~ (college ~ distance)", d)` | `ivregress 2sls register (college = distance), first` | ✅ |
| ex10_5_wald | ratio of reduced form to first stage (`display -.136873/-.482472`) | 186-190 | two `sp.regress` fits | `regress`, `psc` the ratio | ✅ |
| ex10_6_3sls | 3SLS of the same two equations, `corr(u)` | 232 | `sp.three_sls(...)` — check its equation format and whether it matches `reg3` (small-sample options, constant handling) | `reg3 (register = college) (college = distance)` | ✅ if `three_sls` follows reg3; else gap 1 |
| ex10_7_iv | 2SLS with race controls | 271 | `sp.ivreg` | `ivregress 2sls register black hispanic otherrace (college = distance)` | ✅ |
| ex10_8_iv | 2SLS with 4 endogenous (college and its race interactions), 7 instruments | 318-330 | `sp.ivreg` with four endogenous terms | `ivregress 2sls ...` | ✅ |
| ex10_9_3sls_a, _b, _c | three 3SLS systems with different instrument sets | 442, 529, 601 | `sp.three_sls` | `reg3 ...` (as printed) | ✅ / gap 1 |

About 20 results. Effort M (`reg3`).

Note: line 601 writes `hisp` (abbreviation of `hispanic`); Stata accepts unambiguous
abbreviations, Python does not.

### ch11_colombia.py — Randomized lottery with imperfect compliance (PACES)

Original: `original/stata/ch11.txt` (165 lines). Data: `read("ch11_colombia_voucher")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_1_sum | summaries overall and by `won_lottry` | ch11.txt:3-15 | pandas | `summarize` | ✅ |
| ex11_2_<y> | ITT / balance: `finish8th`, `use_fin_aid`, `base_age`, `male` on `won_lottry` | 40-88 | `sp.regress` | `regress` | ✅ (4) |
| ex11_3 | OLS `finish8th ~ use_fin_aid + base_age + male` | 105 | `sp.regress` | `regress` | ✅ |
| ex11_4 | 2SLS: `use_fin_aid` instrumented by `won_lottry`, controls `base_age male`; first stage | 124 | `sp.ivreg("finish8th ~ (use_fin_aid ~ won_lottry) + base_age + male", d)` | `ivregress 2sls finish8th base_age male (use_fin_aid = won_lottry), first` | ✅ |

About 8 results. Effort S.

### ch12_catholic.py — Selection on observables: Catholic schools (NELS:88)

Original: `original/stata/ch12.txt` (2,814 lines; the longest). Data: `read("ch12_catholic")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_1_* | summaries, `table catholic`, `tab faminc8 catholic, chi2` | ch12.txt:3-104 | pandas, `sp.tab` | `summarize`, `tabulate, chi2` | ✅ |
| ex12_2_strat_inc | stratify on 3 income groups (`egen cut(faminc8), at(1,9,11,13)`): per-stratum t tests of `faminc8` and `math12`; per-stratum OLS `math12 ~ catholic` | 123-395 | `pd.cut(..., right=False)` matching `egen cut` (left-closed); `sp.ttest`, `sp.regress` per group | `by catfaminc8: ttest ...`, `by catfaminc8: regress ...` | ✅ (about 9) |
| ex12_3_strat_math | stratify on `math8` (4 groups at 30,38,44,51,80) and on income × math (12 cells): t tests, `statsby` slopes | 449-806 | idem | idem (`statsby` → loop) | ✅ (about 16) |
| ex12_4_cells | `regress math12 catholic i.catfaminc8##i.catmath8` and the no-constant cell-dummy version | 835-933 | `sp.regress` with `C()` terms — match Stata's base levels and term order | `regress math12 catholic i.catfaminc8##i.catmath8` | ✅ (compare the `catholic` coefficient and N; cell terms by name if they map) |
| ex12_5_ols | `math12 ~ inc8 + math8 + mathfam + catholic` (`inc8` = recoded `faminc8`, `mathfam = math8*inc8`) | 988-1014 | `sp.regress` | `regress` | ✅ |
| ex12_6_logit_a, _b | logit of `catholic` on `inc8 math8 mathfam` (± `inc8sq`); predicted `p` | 964-1115 | `sp.logit("catholic ~ inc8 + math8 + mathfam", d)` | `logit` | ✅ |
| ex12_7_pscore_5 | Becker–Ichino `pscore ..., logit numblo(5)`: blocks and balancing test | 1187-1296 | `sp.pscore(d, "catholic", [...], ps_model="logit", n_blocks=5)` | `pscore catholic inc8 math8 mathfam, logit pscore(p) blockid(b) numblo(5)` (st0026, not installed) | ✅ (block boundaries, counts) |
| ex12_8_pscore_5sq | same with `inc8sq` | 1298-1408 | idem | idem | ✅ |
| ex12_9_block_ttest | `by b: ttest math12, by(catholic)` (6 blocks) | 1452 | `sp.ttest` per block | idem | ✅ (6) |
| ex12_10_atts | stratification ATT, bootstrap SE (seed 53156) | 1574-1617 | see gap 2; point estimate by hand: treated-weighted average of block differences | `atts math12 catholic, pscore(p) blockid(b) bootstrap` | ATT ✅, SE 🎲 |
| ex12_11_block_fe | `regress math12 catholic i.b` and the no-constant version; `regress math12 catholic p` | 1785-1878 | `sp.regress` with `C(b)` | idem | ✅ (3) |
| ex12_12_pscore_10 | richer pscore (11 covariates incl. `fhowfar mhowfar fight8 nohw8 disrupt8 riskdrop8`), `numblo(10)` | 1899-2110 | `sp.pscore(..., n_blocks=10)` | idem | ✅ |
| ex12_13_atts_10 | `atts`, bootstrap (seed 7492); block regressions | 2213-2493 | as ex12_10/ex12_11 | idem | ATT ✅, SE 🎲 |
| ex12_14_attnd | nearest-neighbour ATT with common support | 2511-2661 | `sp.psmatch2(d, treat="catholic", outcome="math12", pscore="p", common_support="treated", ties=True)` | `attnd math12 catholic, pscore(p) comsup` (st0026) | ✅ (ATT; SE: attnd's analytic SE — check `se=` option) |
| ex12_15_ipw | inverse-probability weights `1/p`, `1/(1−p)`: weighted totals and means, `regress math12 catholic [aw=pscorewgt]`, and the √w transformed regression | 2683-2771 | pandas for totals; `sp.regress("math12 ~ catholic", d, weights="pscorewgt")`; `sp.ipw(..., estimand="ATE", normalize=True)` gives the same point estimate (check) | `regress math12 catholic [aw=pscorewgt]` | ✅ (5) |

About 45 results, 2 🎲. Effort L (long, many small pieces; the Becker–Ichino commands).

## Book-specific pitfalls

- **Characters lost from the saved pages.** The pages were saved by stripping HTML, so anything
  between `<` and `>` vanished: `if size>=36 & size<=41` appears as `if size>=36 & size`
  (ch09.txt and sas/ch09.txt), and `Pr(T < t)` lines are cut. Recover the conditions from the
  printed N (done above for chapter 9) or from the SAS page, and write in the script which
  conditions were reconstructed. Search every page for a dangling `&` or `size` before writing a
  do-file.
- Commands whose `gen` lines are not on the pages (`offerxfatherdec` in ch08, `small`/`first`
  recodes in ch09, `inc8` recode in ch12 at line 988): rebuild them from the definitions the
  page shows and check against the printed output.
- `pscore`, `atts`, `attnd` (Becker–Ichino, Stata Journal st0026) are not installed in the
  local Stata: install them for the reference run. `reg3`, `svy`, `xtreg`, `tabstat`, `statsby`
  are built-in.
- The pages are Stata 10–12 output (`xi:`, `Std. Dev.` captions); Stata 18 prints differently but
  the numbers must agree with the page — if a Stata 18 number differs from the page, note it
  (the data may have been updated).
- `egen cut(), at()` bins are left-closed, right-open, and values outside `at()` become missing.
- `svy if` subsets the data before the design; `over()`/`subpop()` keep the full design.

## StatsPAI gaps found while planning

1. 3SLS: `sp.three_sls` exists; whether it reproduces `reg3` (default: no small-sample
   correction, `corr(u)` = unstructured, constant in each equation) needs a check — report
   any difference.
2. No Becker–Ichino `atts` (stratification ATT on the `pscore` blocks, with its analytic and
   bootstrap SE). `sp.match(method="stratify", strata="b")` may give the point estimate —
   check before reporting.
3. `sp.lincom` on a survey regression (`SurveyResult`): check that it uses the design degrees of
   freedom like Stata's `lincom` after `svy:`.

## Suggested order

1. ch04, ch11 (S): t tests, OLS, 2SLS.
2. ch09 (S): RD windows (after reconstructing the conditions).
3. ch07 (S–M): random-intercept GLS.
4. ch08 (M): survey design.
5. ch10 (M): IV and 3SLS.
6. ch12 (L): stratification, pscore, matching, weighting — install st0026 first.
