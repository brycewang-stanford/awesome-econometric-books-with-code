# Porting plan: Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences*

Status: **done** (2026-12-08): 45 results, 39 ✅ · 1 ⚠️ · 0 ❌ · 5 🎲 (see the book's README). Departures from this plan: the scripts are ch05_07, ch08, ch09, ch10, ch13_21 and ch23_25; ids are numbered by chapter, not by the book's tables (no copy of the book at hand); ex5_3 is the KS-statistic p-value (the Fisher interval by test inversion is not covered); ch13_21 adds IPW (ATT), AIPW (ATE), the pseudo-outcome test on PSID, and leaves out the ch22 sensitivity analysis; ch23 LATE uses HC0 (Stata `ivregress, vce(robust)`).

The authors publish no code and no data. The port can cover what open
material allows: the randomization-based and Neyman analyses of the experiments in chapters
5–10 on the data that exist, the model-based (Bayesian) analyses of chapters 8, 9, 10 and 25
reproduced by Matsuura, and the observational-study tools of Parts III–IV (propensity score,
trimming, subclassification, matching) on Lalonde's NSW data with Dehejia's CPS and PSID
comparison groups.

**Read first.** This book needs the printed book at hand: the only executable reference code
(Matsuura's) covers four chapters, so example numbers, table numbers and the exact samples of the
other chapters must be taken from the book itself. Do not invent table numbers; where the book's
own data are not open (see Gaps), skip the example and list it as not covered.

## Scope

- Book's code: none from the authors. `original/Imbens_and_Rubin_2015/` (16 files, 735 lines):
  Matsuura's R drivers (`cmdstanr`) and Stan models for chapter 8 (four models on NSW), chapter 9
  (STAR, stratified), chapter 10 (Electric Company, paired) and chapter 25 (flu-vaccine
  encouragement, principal stratification), with his printed posterior summaries as comments at
  the end of each `run-*.R` and in `chap25/output/result-summary.txt`.
- Data module: `ir_data.py` — `read("nsw_dw")` (445 × 11, Matsuura's copy), `read("STAR_Imbens_Rubin_Chap9")`
  (68 classes × 4: `schoolID classID W Y`), `read("CTW_Imbens_Rubin_Chap10")` (16 × 4: pair `G`,
  `W`, pre-test `X`, `Y`), `read("flu")` (2,891 × 7), and Dehejia's `dehejia_nsw_dw` (445),
  `dehejia_cps_controls` (15,992), `dehejia_psid_controls` (2,490), all with
  `treat age education black hispanic married nodegree re74 re75 re78`.
- Planned scripts: 6 (ch05_07, ch08, ch09, ch10, ch13_18, ch23_25), about 45 examples: about 30
  checkable against Stata (exact or deterministic), about 10 🎲 (Monte Carlo p-values, MCMC
  posterior summaries), a few ⛔ (Stan models with no Stata/StatsPAI counterpart).
- Out of scope: chapters whose data are not open (e.g. the Imbens–Rubin–Sacerdote lottery data,
  the Reinisch et al. barbiturate data, the honey/teacher-incentive style examples if the book
  uses unpublished extracts) — list them in the README as not covered.

## Chapter plan

### ch05_07_randomized.py — Fisher exact p-values, Neyman inference, regression (chapters 5–7)

Data: the NSW experimental sample, `read("dehejia_nsw_dw")` (185 treated, 260 controls). Check
in the book which tables of chapters 5–7 use the NSW data; the methods below are those chapters'
methods, and NSW is the one open experimental data set the book analyses.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_fep | Fisher exact p-value of the sharp null, statistic = difference in means, by Monte Carlo (445 units: enumeration impossible) | book ch5 | `sp.ri_test(d, "re78", "treat", stat="diff_means", n_perms=R, seed=...)` or `sp.fisher_exact(d, "re78", "treat", n_perm=R)` | `ritest treat (r(mu_2)-r(mu_1)), reps(R) seed(...): ttest re78, by(treat)` (installed) or `permute` | 🎲 (`PARITY_MC = {"ex5_1_fep": R}`) |
| ex5_2_fep_rank | the same with the rank statistic | book ch5 | `sp.ri_test(..., stat=...)` — check which rank statistics `ri_test` offers; else compute ranks first | idem on ranks | 🎲 |
| ex5_3_fep_ci | Fisher interval by inverting the test over a grid of constant effects | book ch5 | loop of `sp.ri_test` over a grid | loop of `ritest` | 🎲 (`PARITY_MC = ("grid", step)`) |
| ex6_1_neyman | difference in means with Neyman variance `s1²/n1 + s0²/n0` | book ch6 | `sp.difference_in_means(d, "re78", "treat")` | `ttest re78, by(treat) unequal` (SE = Neyman; df Satterthwaite) | ✅ |
| ex6_2_neyman_sub | the same within subpopulations (e.g. by `re75 == 0`) | book ch6 | idem on subsets | idem with `if` | ✅ |
| ex7_1_reg | OLS of `re78` on `treat`, robust (EHW) SEs | book ch7 | `sp.regress("re78 ~ treat", d, robust="hc1")` — the book uses the heteroskedasticity-robust variance; check HC0 vs HC1 vs HC2 in the book's table | `regress re78 treat, vce(robust)` (or `vce(hc2)`) | ✅ |
| ex7_2_reg_cov | + covariates (`age education married nodegree black re74 re75` and earnings-zero dummies) | book ch7 | idem | idem | ✅ |
| ex7_3_reg_int | + treatment × centred covariates (Lin's estimator) | book ch7 | build centred interactions; `sp.regress` (`robust="hc2"`) | `regress re78 treat##c.(centred covariates), vce(hc2)` | ✅ |

About 10 results, 3 🎲.

### ch08_model_based.py — Model-based imputation in completely randomized experiments

Original: `chap08/run-model1.R` … `run-model4.R` and `model/chap08-model1.stan` … `model4.stan`
(4 Stan models, 256 lines). Data: `read("nsw_dw")`; outcome `re78/1000`; model 3–4 covariates:
`intercept age education married nodegree black re74/1000 re74pos re75/1000 re75pos`
(`re74pos = re74 > 0`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_m1 | normal model, no covariates, correlation ρ ≈ 1 between potential outcomes: posterior mean/SD of the finite-sample ATE `tau_fs` and quantile effects | run-model1.R:1-17 (Matsuura prints 1.79 (0.63)) | no StatsPAI function for model-based imputation of missing potential outcomes (gap 1); `sp.bayes_regress` covers the regression part only | `bayesmh` with a custom imputation step is not standard | ⛔ (document Matsuura's numbers as the reference; no parity) |
| ex8_2_m2 | ρ = 0 version | run-model2.R | idem | — | ⛔ |
| ex8_3_m3 | separate normal regressions by arm with covariates | run-model3.R (1.57 (0.50)) | gap 1 | — | ⛔ |
| ex8_4_m4 | two-part (zero-inflated log-normal) model for earnings | run-model4.R, model4.stan (81 lines) | gap 1 | — | ⛔ |
| ex8_5_ols_parts | the deterministic building blocks: OLS of `re78/1000` on the covariates **within each arm** (the posterior means of model 3's β under flat priors approach these) | model3.stan | `sp.regress` per arm | `regress ... if treat==1` / `==0` | ✅ (as an anchor, not as the book's number) |

1 checkable block, 4 ⛔. Effort M if gap 1 is closed in StatsPAI; otherwise S (document only).

### ch09_stratified.py — Stratified randomized experiments: Project STAR

Original: `chap09/run-model.R` (21 lines), `model/chap09-model.stan` (57 lines). Data:
`read("STAR_Imbens_Rubin_Chap9")` — 68 classes in schools (`schoolID`), `W` = small class,
`Y` = class-average outcome.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_neyman | stratified Neyman estimator: within-school differences weighted by school size, with the stratified variance | book ch9 | `sp.difference_in_means(d, "Y", "W", blocks="schoolID")` | by-hand in Stata (`collapse` by school and arm, then weighted sum) — no single built-in | ✅ |
| ex9_2_fep | Fisher exact p-value with assignment permuted within schools | book ch9 | `sp.ri_test(d, "Y", "W", strata="schoolID", n_perms=R)` (enumerates when the number of within-school assignments ≤ `n_perms` — compute that number first) | `ritest W _b[W], strata(schoolID) reps(R): regress Y W i.schoolID` | ✅ if enumerated on both sides (feed Stata the enumerated assignments from CSV), else 🎲 |
| ex9_3_reg | regression with school fixed effects (and the interacted version) | book ch9 | `sp.regress("Y ~ W + C(schoolID)", d, robust="hc1")` | `regress Y W i.schoolID, vce(robust)` | ✅ |
| ex9_4_bayes | hierarchical model: `tau_fs` posterior 0.224 (0.069) and log SDs | run-model.R:12-21 | gap 1 | — | ⛔ |

About 5 results. Effort S–M.

### ch10_paired.py — Paired randomized experiments: the Electric Company

Original: `chap10/run-model.R` (14 lines), `model/chap10-model.stan` (49 lines). Data:
`read("CTW_Imbens_Rubin_Chap10")` — 8 pairs (`G`), 16 units, pre-test `X`, post-test `Y`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_1_tau | average of the within-pair differences and its paired variance | book ch10 | `sp.difference_in_means(d, "Y", "W", blocks="G")` (pairs: variance of the pair differences, J − 1 df) | reshape wide by pair; `ttest Y1 == Y0` | ✅ |
| ex10_2_fep | exact Fisher p-value: all 2⁸ = 256 within-pair assignments | book ch10 | `sp.ri_test(d, "Y", "W", strata="G", n_perms=1000)` (≤ 1000 assignments → enumerated, exact) | loop over the 256 sign vectors (generate them in Python, write CSV, read in Stata) | ✅ |
| ex10_3_reg_x | regression adjustment with the pre-test `X` and pair effects | book ch10 | `sp.regress("Y ~ W + X + C(G)", d)` | `regress Y W X i.G` | ✅ |
| ex10_4_bayes | model-based: `tau_fs` 8.47 (1.68) | run-model.R:1-14 | gap 1 | — | ⛔ |

About 4 results. Effort S.

### ch13_18_observational.py — Propensity score, overlap, trimming, subclassification, matching (Parts III–IV)

Data: NSW treated (`dehejia_nsw_dw` with `treat == 1`, 185) combined with `dehejia_cps_controls`
or `dehejia_psid_controls` (the "Lalonde non-experimental" samples). The book's own extracts may
differ in details (README gap); report N and check it against the book's tables before claiming
anything is "the book's number".

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_1_ps_select | propensity score with Imbens–Rubin's stepwise selection of linear terms (C_lin = 1) and second-order terms (C_qua = 2.71) by likelihood-ratio statistics | book ch13 | no StatsPAI function for this selection algorithm (gap 2); write the loop with `sp.logit` | loop of `logit` + `lrtest` | ✅ (the selected terms and the final logit) |
| ex13_2_ps | the final logit and the estimated linearized score | book ch13 | `sp.logit` | `logit` | ✅ |
| ex14_1_overlap | normalized differences, log ratio of SDs, coverage frequencies | book ch14 | `sp.bal_tab(d, "treat", covs)` (check that "std" uses the book's denominator `sqrt((s1²+s0²)/2)`) | `tebalance summarize` needs a `teffects` fit; compute by hand with `summarize` | ✅ |
| ex16_1_trim | optimal trimming (Crump, Hotz, Imbens and Mitnik): threshold α and trimmed N | book ch16 | `sp.trimming(d, "treat", covs, method="crump")` | by hand: the α rule from the logit score (no built-in) | ✅ |
| ex17_1_blocks | subclassification on the score: blocks by the book's splitting rule, within-block estimates, overall ATE/ATT | book ch17 | `sp.pscore` gives Becker–Ichino blocks, not Imbens–Rubin's t-statistic splitting rule — check (gap 3); `sp.match(method="stratify", strata=...)` for the estimate | `pscore` (st0026, not installed) / by hand | ✅ for the estimate given the blocks; blocks ⚠️ until gap 3 is settled |
| ex18_1_match | bias-adjusted nearest-neighbour matching with replacement (Abadie–Imbens), ATT/ATE, M = 1 and 4 | book ch18 | `sp.match(d, y="re78", treat="treat", covariates=covs, method="nnmatch", estimand="ATT", n_matches=1, bias_adjust=True)` | `teffects nnmatch (re78 covs) (treat), atet nneighbor(1) biasadj(covs)` | ✅ |
| ex18_2_match_ate | ATE version, robust AI variance | book ch18 | idem `estimand="ATE"` | idem `ate` | ✅ |
| ex19_1_ipw_dr | weighting and doubly robust estimates on the trimmed sample (if the book reports them) | book ch19 | `sp.ipw(..., se_method="sandwich")`, `sp.aipw(..., cross_fit=False)` | `teffects ipw`, `teffects aipw` | ✅ |
| ex21_1_pseudo | pseudo-outcome test of unconfoundedness: "effect" of treatment on `re75` (lagged earnings) | book ch21 | same estimators with `re75` as outcome | idem | ✅ |
| ex22_1_sens | sensitivity analysis | book ch22 | `sp.rosenbaum_bounds` on matched pairs (if the book's analysis is Rosenbaum-style); else ⛔ | `rbounds` (installed) | ✅ / ⛔ — check the book's method |

About 15 results. Effort L (the selection algorithm and block rule must follow the book exactly).

### ch23_25_iv.py — Noncompliance: ITT, LATE, principal stratification (chapters 23–25)

Original: `chap25/run-model.R` (32 lines), `post-processing.R` (70 lines), `model/model.stan`
(150 lines), `output/result-summary.txt`. Data: `read("flu")`, restricted to `female == 1`;
`Z = treatment.assigned`, `W_obs = treatment.received`, `Y_obs = outcome`, covariates
`age` (rescaled `(age − 65)/10`), `copd`, `heart.disease`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex23_1_itt_w | ITT on receipt: `W_obs ~ Z` (Neyman) | result-summary.txt (0.10) | `sp.difference_in_means(d, "W_obs", "Z")` | `ttest W_obs, by(Z) unequal` | ✅ |
| ex23_2_itt_y | ITT on the outcome | (−0.01) | idem | idem | ✅ |
| ex23_3_late | moment-based LATE = ITT_Y / ITT_W, with delta-method SE | (−0.15) | `sp.ivreg("Y_obs ~ (W_obs ~ Z)", d, robust="hc1")` | `ivregress 2sls Y_obs (W_obs = Z), vce(robust)` | ✅ |
| ex23_4_late_cov | LATE with covariates | — | `sp.ivreg` + covariates | idem | ✅ |
| ex25_1_bayes_ps | Bayesian principal-stratification model (compliers / never-takers / always-takers, exclusion for never-takers relaxed): posterior of `tau_late` −0.15 (−0.36, 0.00) and 24 stratum parameters | run-model.R, model.stan, result-summary.txt | `sp.principal_strat(d, y="Y_obs", treat="Z", strata="W_obs", method="monotonicity", covariates=[...])` is frequentist (bounds/moment-based), not this Bayesian model — gap 1 | no Stata equivalent (`bayesmh` with a custom mixture likelihood is possible but not standard) | ⛔ for the Bayesian numbers; ✅ for the complier shares and the moment-based LATE |
| ex24_1_strata_shares | shares of compliers, never-takers, always-takers by moments | — | `sp.principal_strat(...)` (check what it reports) | by hand from the 2×2 table | ✅ |

About 8 results. Effort M.

## Book-specific pitfalls

- No author code: every "book number" must be checked against the printed book. Matsuura's
  printed posterior summaries are MCMC output (Stan, seed 123, 4 chains): they are 🎲 references
  at best and are not reproducible bit for bit by any other sampler.
- `nsw_dw` (Matsuura's CSV) and `dehejia_nsw_dw` hold the same 445 units; check they are
  identical and use one (the script must say which).
- Dehejia's CPS/PSID files are Dehejia–Wahba's versions of Lalonde's comparison groups; the book
  works with its own extracts and earnings scaling (thousands of dollars). Scale `re74 re75 re78`
  by 1/1000 where the book does.
- Exact Fisher p-values: with small designs (chapter 10: 256 assignments; check chapter 9's
  count) enumerate on both sides; generate the assignment list in Python and let Stata read it,
  so both use the same set.
- Neyman variance: `ttest, unequal` gives the Neyman SE; its df is Satterthwaite's — compare the
  SE, not the p-value, unless `sp.difference_in_means` uses the same df (it says it does for
  complete randomization).
- The flu data column names contain dots (`treatment.assigned`); rename in Python and in Stata.

## StatsPAI gaps found while planning

1. No model-based (Bayesian) imputation of missing potential outcomes for randomized
   experiments (chapters 8–10) and no Bayesian principal-stratification model (chapter 25);
   `sp.bayes_regress` and `sp.principal_strat` cover neighbouring ground only.
2. No implementation of Imbens–Rubin's propensity-score specification algorithm (stepwise
   linear and quadratic terms with thresholds C_lin, C_qua).
3. Blocking on the propensity score by Imbens–Rubin's rule (split a block while the t statistic
   of the linearized score exceeds a threshold and both halves keep enough units) — `sp.pscore`
   implements Becker–Ichino's rule instead; check before reporting.

## Suggested order

1. ch10 (S): tiny, exact enumeration — sets the Fisher-test machinery.
2. ch09 (S–M): stratified versions.
3. ch05_07 (S): NSW experiment.
4. ch23_25 (M): ITT, LATE, strata shares; Bayesian part documented only.
5. ch13_18 (L): observational tools on Lalonde/CPS/PSID; settle gaps 2–3 first.
6. ch08 (S/M): document Matsuura's models; port only if StatsPAI adds gap 1.
