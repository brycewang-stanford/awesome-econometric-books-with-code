# Porting plan: van der Laan, Coyle, Hejazi, Malenica, Phillips and Hubbard, *Targeted Learning in R* (tlverse handbook)

Status: **done** (2026-12-08). 8 chapter scripts (ch03, ch05–ch11) and their do-files, 24
results (25 since 2026-12-25): 24 ✅, 0 ⚠️, 1 ❌ (`ex5_5_m2`: a seasonal ARIMA whose likelihood has several
local maxima; on one window Stata's fit is not stationary), no 🎲. See [`README.md`](README.md) and
[`parity/PARITY.md`](parity/PARITY.md). Deviations from the plan below:

- Fewer, larger examples than planned (24 against about 45): each `Fit`/`scalars` id holds
  several numbers (all summaries of Ch. 3, all folds of an ARIMA, all seven TSMs), and the
  Super Learner, random-forest and SL-TMLE results are printed in the scripts instead of
  being listed as 🎲 ids (they use scikit-learn stand-ins and have no Stata counterpart).
- Ch. 7: the TSMs of all seven arms are compared (`sp.tmle(estimand="EY1")` on each arm's
  indicator with a binary logit g), not only a two-arm restriction.
- Ch. 9: compared through `sp.lmtp` with its default logistic learners against a hand-coded
  Stata version of the same algorithm (`stata/lmtp1.ado`), instead of a parametric normal
  density (StatsPAI has no density-based shift TMLE). The simulated data are drawn with
  NumPy in `tlfit.shift_sim`, not compared as an example of their own.
- Ch. 10: the added example uses `sp.mediation_decompose` (one mediator, `aged`, with the
  treatment–mediator interaction, delta-method SEs) rather than `sp.mediate` with bootstrap.
- Ch. 11 is included: Kaplan–Meier curves by arm (`sts list`), not the survival TMLE.
- Helper module `tlfit.py` (data preparation as tlverse does it, Stata inputs) and
  book-local `stata/pnum.ado`, `pbse.ado`, `tmle_ate.ado`, `lmtp1.ado`.

The handbook teaches cross-validation (origami), Super
Learner ensembles (sl3) and targeted maximum likelihood estimation (tmle3
and its extensions: optimal treatment rules, stochastic shift
interventions, mediation, survival). The port re-runs each chapter in
StatsPAI. Because the ensembles are random (folds, random forests,
xgboost), parity with Stata is planned on a **deterministic core**: the
same folds and the same parametric learners (GLM / OLS) on both sides,
with the TMLE targeting step coded in Stata by hand. The ML-ensemble
numbers themselves are reported but not compared.

## Scope

- Book's code: R. `original/R_code/NN-<chapter>.R` (the code extracted
  from each `.Rmd`; chunk labels `## ----<label>---`) — 2,185 lines in
  total. Chapters with code: 3 (data), 4 (roadmap, a DAG only),
  5 origami (304 lines), 6 sl3 (935), 7 tmle3 (177), 8 tmle3mopttx (309),
  9 tmle3shift (177), 10 tmle3mediate (152), 11 tmle3survival (80; a draft
  the online book leaves out). `original/*.Rmd` hold the same code plus
  text; use them for the book's printed results.
- Data module: `tlv_data.py` — `read(name)`, `names()`:
  `washb_data` (4,695 × 28; `tr` has 7 arms: Control 1,178,
  Nutrition + WSH 598, …; missing `momage` 18, `momheight` 31),
  `AirPassengers` (144 × 2: `time, value`), `chspred` (4,590 × 28),
  `cpp` (1,912 × 33), `data_bin` (1,000 × 5: `W1 W2 W3 A Y`),
  `data_cat_realistic` (1,000 × 6), `veteran` (137 × 9; drop the
  `Unnamed: 0` index column), `NHEFS` (unused by the code).
- Planned scripts: 7 (ch03, ch05, ch06, ch07, ch08, ch09, ch10; ch11
  optional). About 45 examples: about 20 checkable against Stata (✅),
  about 12 Monte Carlo / random (🎲), about 13 not comparable (⛔).
- Out of scope: Chapter 1–2 (no computation), Chapter 4 (a `dagitty`
  DAG drawn with ggdag — optionally `sp.dag` for the drawing, no parity),
  plots, `sl3_list_learners()` / `sl3_list_properties()` listings,
  `Lrnr_cv` internals and print methods.

### Parity strategy for TMLE / Super Learner (read first)

TMLE = (1) initial estimates Q̄(A,W) and g(W) from Super Learner, (2) a
logistic fluctuation along the clever covariate H = I(A=a)/g − I(A=a′)/(1−g),
(3) plug-in ψ and influence-curve SE. Only step 1 is random.

1. **Deterministic core (✅)**: fit Q̄ and g by GLM (OLS for continuous
   `whz` after scaling to [0,1] as tmle3 does, logit for g) on fixed
   folds exported from Python. Pass the resulting predictions to StatsPAI
   with `sp.tmle(..., Q=Q_hat, g1W=g_hat)` (both arguments exist in
   1.47.0) and compute the same in Stata:
   - `logit` for g, `regress`/`predict` for Q̄;
   - fluctuation: `glm y_s H, family(binomial) link(logit) offset(logitQ) noconstant`
     (y scaled to [0,1] with the bounds tmle3 uses — `min/max` of Y);
   - ψ = mean(Q̄*₁ − Q̄*₀) rescaled; SE = sd(IC)/√n, in Mata.
   - Check against `teffects aipw (whz W..., ) (tr W..., logit)` only as
     context: AIPW and TMLE are asymptotically equivalent, not equal.
2. **Super Learner itself (🎲)**: `sp.super_learner(X, y, library=[...],
   n_folds=, random_state=)` with scikit-learn learners standing in for
   `Lrnr_mean`, `Lrnr_glm`, `Lrnr_glmnet`, `Lrnr_ranger`, `Lrnr_xgboost`.
   Report the SL weights and CV risks; compare with the book's printed
   values in the markdown only. In Stata, `pystacked` (installed) calls
   scikit-learn too — it is not an independent check, so do not count it
   as parity.
3. `eltmle` (SSC, Luque-Fernandez) is **not installed**; it runs the
   ensemble through R's SuperLearner. Do not add it: the deterministic
   core above is a stronger check.

## Chapter plan

Script numbers are the handbook's chapter numbers (same as the file
prefixes).

### ch03_data.py — The WASH Benefits data
Original: `original/R_code/03-data.R:1–20` (`read_csv`, `skim`).
Data: `read("washb_data")`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex3_1 | `skim(dat)`: n, missing, mean, sd, quantiles of every numeric column | 03-data.R:13–20 | `sp.sumstats(d)` (exists in 1.47.0; check its quantile definition against Stata's) | `summarize, detail`; `misstable summarize` | ✅ |
| ex3_2 | Frequencies of `tr` and other factors | 03-data.R | pandas `value_counts` | `tabulate tr` | ✅ |

### ch05_origami.py — Cross-validation (origami)
Original: `original/R_code/05-origami.R`. Data: `washb_data` first 30
rows (`n_samp <- 30`, lines 16–19) for the fold illustrations; then
`drop_na()` and first 500 rows (lines 125–127) for the CV examples;
`AirPassengers` for time-series CV.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex5_1_folds | Resubstitution, LOO, V-fold (V=2), Monte Carlo (V=2, p=0.2), bootstrap (V=2) folds on n=30 | 05-origami.R:30–57 | `sp.kfold_split(n, k, seed)` for V-fold; NumPy for the others | — (fold indices, no estimate) | ⛔ (random partitions; show them, no parity) |
| ex5_2_ts_folds | Rolling origin / rolling window folds on AirPassengers (`first_window=36, validation_size=24, batch=10`) | 05-origami.R:79–100, 242–250 | NumPy index arithmetic | Stata `forvalues` over the same windows | ✅ (deterministic: number of folds and index ranges) |
| ex5_3_lm | `lm(whz ~ ., data)` on the 500-row sample; in-sample MSE | 05-origami.R:149–156 | `sp.regress("whz ~ " + " + ".join(covars), data=d)` with `tr` and other factors as `C()`; R's `~ .` dummy-codes factors with the first level as base | `regress whz i.tr i.(other factors) ...` (match the base levels) | ✅ |
| ex5_4_cvlm | 10-fold CV MSE of that OLS (`make_folds` default V=10) | 05-origami.R:182–197 | `sp.kfold_split(500, 10, seed)` → write folds to CSV; loop `sp.regress` | Stata reads the fold id, loops `regress` on training, `predict` on validation | ✅ (same folds) |
| ex5_5_cvrf | 10-fold CV MSE of a random forest (`randomForest`) | 05-origami.R:199–235 | `sklearn.ensemble.RandomForestRegressor` (no StatsPAI RF wrapper named here) | none | ⛔ 🎲 |
| ex5_6_arima | Rolling-origin CV MSE of ARIMA(0,1,1) and ARIMA(5,1,1) on log10(AirPassengers), back-transformed `10^pred` | 05-origami.R:256–304 | `sp.arima` (exists in 1.47.0; check that it offers exact ML) | `arima lvalue, arima(0,1,1)` / `arima(5,1,1)` on each training window; `predict, dynamic()` | ✅ (ML ARIMA: match the likelihood — R `arima` default is CSS-ML; use `method="ML"`-equivalent on both sides and say so) |

### ch06_sl3.py — Super Learning (sl3)
Original: `original/R_code/06-sl3.R` (935 lines). Data: `washb_data`
(`whz` outcome; covariates all except `whz`; `tr` and factors one-hot;
sl3's task imputes missing covariates with median/mode and adds
`delta_momage`, `delta_momheight` indicators — reproduce that by hand,
lines 648–677). `chspred` for the exercise (outcome `mi`, lines 862–935).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex6_1_task | Imputation + missingness indicators that `make_sl3_Task` adds | 06-sl3.R:41–57, 648–677 | pandas | `summarize, detail` → `replace` with median; `gen delta_ = !missing()` | ✅ (imputed values, counts) |
| ex6_2_glm | The GLM learner's full-data predictions (`Lrnr_glm`) | 06-sl3.R:122–136 | `sp.regress` / `sp.glm` predictions | `regress` + `predict` | ✅ |
| ex6_3_sl | SL with stack {glm, mean, ridge, lasso, polspline, earth, hal, ranger, xgboost, gam, bayesglm} and NNLS metalearner, `set.seed(4197)` | 06-sl3.R:66–116 | `sp.super_learner(X, y, library=[...], n_folds=10, random_state=4197)`; several learners (polspline, earth, hal9001, bayesglm) have no direct sklearn twin — use `sp.HALRegressor` for hal, drop or substitute the others and say which | none | 🎲 (report weights, CV risk) |
| ex6_4_cvrisk | CV risk by learner, and "by hand" from fold predictions | 06-sl3.R:353–408 | from `sp.super_learner` result | given exported fold predictions, Stata computes mean squared error per learner | ✅ for the arithmetic on shared predictions; the predictions themselves 🎲 |
| ex6_5_cf | Counterfactual predictions setting `tr` to a static / dynamic regime | 06-sl3.R:281–338 | predict from the fitted SL on modified data | — | 🎲 |
| ex6_6_dsl | Discrete SL (`Lrnr_cv_selector`) and ensemble-in-stack | 06-sl3.R:556–630 | `sp.super_learner` with a discrete selector (check option; if absent, pick the min-CV-risk learner by hand) → gap if missing | none | 🎲 |
| ex6_7_varimp | Permutation variable importance (`importance()`) | 06-sl3.R:805–835 | no StatsPAI SL variable-importance function found | none | ⛔ |
| ex6_8_screeners | Screeners (`Lrnr_screener_importance`, `_coefs`, `_correlation`) | 06-sl3.R:747–803 | none | none | ⛔ |
| ex6_9_chspred | Exercise: SL for `mi` on `chspred` with glm, lasso, ridge, … | 06-sl3.R:862–935 (`eval=FALSE`) | `sp.super_learner(..., task="classification")` | `logit mi ...` for the GLM member only | ✅ GLM member, 🎲 ensemble |

### ch07_tmle3.py — TMLE for the ATE (tmle3)
Original: `original/R_code/07-tmle3.R`. Data: `washb_data`; W = 25
covariates (lines 27–41), A = `tr`, Y = `whz`; `process_missing`
(lines 43–47): drops rows with missing A or Y, imputes W (median/mode)
and adds `delta_*` indicators. ATE of `"Nutrition + WSH"` vs `"Control"`
(lines 49–54) — rows in other arms stay in the data for fitting g
(multinomial over 7 arms!).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex7_1_tmle_sl | `tmle3(tmle_ATE(...))` with SL {mean, ranger} for Q (NNLS) and g (multinomial solnp) — the book's headline estimate | 07-tmle3.R:56–87 | `sp.tmle(d2, "whz", "A", W, outcome_library=[...], propensity_library=[...], n_folds=10, random_state=)`; StatsPAI's `tmle` takes a binary treatment: restrict to the two arms and say so (tmle3 fits g on all 7 arms) | none | 🎲 (and ⚠️ design difference) |
| ex7_2_tmle_glm | Same ATE with GLM Q̄ (OLS on A, W) and logit g on the two arms, CV-TMLE off (`cvtmle = FALSE`, lines 112–117) | constructed from 07-tmle3.R:96–130 | `sp.tmle(..., Q=Qhat, g1W=ghat)` with Qhat/ghat from `sp.regress`/`sp.logit` | `regress`, `logit`, `glm ..., offset() noconstant`, Mata IC | ✅ |
| ex7_2b_aipw | AIPW with the same GLMs (context) | — | `sp.aipw(..., cross_fit=False)` | `teffects aipw (whz W) (A W, logit)` | ✅ (AIPW vs AIPW) |
| ex7_3_tsm | Treatment-specific means for all arms + delta-method ATE (`tmle_TSM_all`, `Param_delta`) | 07-tmle3.R:132–157 | no StatsPAI multi-arm TSM-TMLE; for GLM learners compute the TSM per arm with `sp.tmle(Q=, g1W=)` on each arm vs rest (check if `estimand` accepts "TSM"; else gap) | `teffects aipw` with multivalued `tr` gives POmeans (context); hand-coded TMLE per arm (Mata) | ✅ for the hand-coded GLM version |
| ex7_4_cpp | Exercise: `cpp`, `haz01` on `parity01` with logistic-loss metalearner | 07-tmle3.R:159–177 | `sp.tmle` on binary outcome | GLM core as ex7_2 | ✅ (GLM core), 🎲 SL |

### ch08_mopttx.py — Optimal individualized treatment rules (tmle3mopttx)
Original: `original/R_code/08-tmle3mopttx.R`, `set.seed(111)` line 12.
Data: `data_bin` (binary A), `data_cat_realistic` (categorical A, 4 levels).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_1_blip | Mean outcome under the estimated optimal rule (`tmle3_mopttx_blip_revere`, V = W1..W3), xgboost/glm/lasso learners | 08-tmle3mopttx.R:29–77 | no StatsPAI TMLE for the value of an estimated optimal rule; nearest: `sp.policy_tree` + `sp.policy_learning.doubly_robust` / `sp.policy_value` | none | ⛔ (gap) |
| ex8_2_resource | Resource-constrained rule | 08-tmle3mopttx.R:79–101 | none | none | ⛔ |
| ex8_3_cat | Categorical treatment rules (complex, simple, realistic) | 08-tmle3mopttx.R:119–224 | none | none | ⛔ |
| ex8_4_vim | Variable importance via optimal rules (`tmle3_mopttx_vim`) | 08-tmle3mopttx.R:278–309 | none | none | ⛔ |
| ex8_5_blip_glm | (Added, labelled as not in the book) blip = E[Y|A=1,W] − E[Y|A=0,W] from a GLM, rule = 1(blip>0), DR value of that rule | — | `sp.logit` + `sp.policy_value(scores, policy)` | `logit`, `predict`, Mata | ✅ — only if the porter wants one checked number here |

### ch09_shift.py — Stochastic shift interventions (tmle3shift)
Original: `original/R_code/09-tmle3shift.R`. Simulated data, lines
55–64: n=400, `W1,W2 ~ Bern(0.5)`. `W` is an n×2 matrix, and
`rnorm(n_obs, mean = tx_mult * W)` / `rbinom(n_obs, 1, plogis(A + W))`
use only the first n elements of the matrix (column 1), so in effect
`A ~ N(2·W1, 1)` and `Y ~ Bern(plogis(A + W1))`; W2 is noise. The only seed is the handbook-wide
`set.seed(34729)` in `original/_common.R:3`; draw in Python regardless. WASH data at lines
126–166 (`momage` > shift, eval=FALSE for the fit).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex9_1_sim | The simulated data | 09-tmle3shift.R:55–64 | NumPy, written to CSV | Stata reads it | 🎲 PARITY_MC |
| ex9_2_shift | TMLE of E[Y(A+0.5)] with HAL conditional density for g (`haldensify`) | 09-tmle3shift.R:85–97 | `sp.lmtp(d, "Y", ["A"], shift=..., outcome_learner=, ratio_learner=)` — a density-ratio (LMTP) estimator, not tmle3shift's density-based TMLE: same estimand, different nuisance estimation | none | 🎲/⛔ (different nuisance; report) |
| ex9_3_shift_param | (Added) same estimand with a parametric normal density for A|W and logit Q̄: closed-form g-ratio, TMLE update | — | `sp.lmtp` with GLM learners, or NumPy | Stata: `regress A W1 W2` (normal density), `logit Y A W1 W2`, Mata TMLE update | ✅ (deterministic core) |
| ex9_4_vimshift | Grid of shifts δ ∈ {−1, 0, 1} and MSM (`tmle_vimshift_delta`, `_msm`) | 09-tmle3shift.R:100–122 | loop `sp.lmtp` over δ; MSM slope by WLS of the estimates | from ex9_3 per δ, then `regress` | ✅ on the parametric core, 🎲 otherwise |

### ch10_mediation.py — Causal mediation (tmle3mediate)
Original: `original/R_code/10-tmle3mediate.R`. Data: `washb_data`,
random 600 rows (`sample(.N, 600)`, line 43; only seed is `_common.R:3`;
draw the row index in Python and save it), `tr := tr != "Control"`
(line 44). Nodes (lines 47–56): W = `momage momedu momheight hfiacat Nlt18
Ncomp watmin elec floor walls roof`, A = `tr`, Z = (`sex`, `month`,
`aged`), Y = `whz`; then `process_missing`. Lasso/enet/glm SL learners
(lines 65–98).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_1_nie | NIE (`tmle_NIE`) with cross-fitted lasso nuisances | 10-tmle3mediate.R:100–110 | `sp.mediate(...)` is product-of-coefficients / simulation (Imai), not the TMLE of the natural indirect effect; `sp.mediation_decompose` — check whether it implements the efficient one-step/TMLE for NIE/NDE; if not, gap | none | ⛔ (or 🎲 if StatsPAI has an efficient estimator) |
| ex10_2_nde | NDE (`tmle_NDE`) | 10-tmle3mediate.R:112–122 | as above | none | ⛔ |
| ex10_3_linear | (Added) linear-model mediation on the same 600 rows with one mediator at a time (`sp.mediate` takes a single `mediator`): NIE = a·b, NDE = c′ | — | `sp.mediate(..., mediator_model="linear", outcome_model="linear")` point estimates | `regress Z tr W`, `regress whz tr Z W`, `nlcom _b[...]*_b[...]` (or `sem`/`estat teffects`) | ✅ point estimates; bootstrap SE 🎲 |
| ex10_4_pide | Population intervention (in)direct effects (`tmle_medshift`) | 10-tmle3mediate.R:124–152 (eval=FALSE) | none | none | ⛔ (not run in the book either) |

### ch11_survival.py — draft chapter (optional)
Original: `original/R_code/11-tmle3survival.R` (draft, not in the online
book). Data: `read("veteran")` (137 rows). `tmle_survival` on long-format
data. StatsPAI: `sp.ltmle_survival(...)` exists but is longitudinal TMLE
with discrete-time hazards — check its data layout. Stata:
`stset time, failure(status)`; `sts list` / `stcox` as context only.
Parity ⛔ except the Kaplan–Meier context (`sp.kaplan_meier` vs `sts list`,
✅). Write last, or skip with a note.

## Book-specific pitfalls

- **Outcome scaling in TMLE**: tmle3 maps continuous Y to [0,1] with
  (Y − min)/(max − min) before the logistic fluctuation, then back.
  `sp.tmle` — check that it does the same (`q_bound`, `fluctuation`
  arguments); Stata code must do it explicitly.
- **g bounds**: tmle3's likelihood factors bound g away from 0 by a
  package default (look it up in the tmle3 version pinned in the
  handbook's renv.lock before porting); `sp.tmle` default is
  `propensity_bounds=(0.025, 0.975)`. Set the same bound on both sides
  and in the Stata code.
- **CV-TMLE**: tmle3 is CV-TMLE by default (`cvtmle = TRUE`: initial
  fits use out-of-fold predictions). For the deterministic ✅ core turn
  it off on both sides (lines 112–117 show the option) or export the
  folds and use out-of-fold GLM predictions in both.
- **Multinomial g**: the book's g is a 7-arm multinomial; StatsPAI's
  `tmle` is binary-treatment. Restricting to two arms changes the
  estimand only through the fitting sample — say so in PARITY_NOTES.
- **`process_missing`** removes rows with missing A or Y and imputes W
  (median for continuous, mode for factors) plus `delta_` indicators.
  Reproduce exactly; the imputed medians are a ✅ check (ex6_1).
- **`whz ~ .` in R** turns every character/factor column into dummies
  with the first level (alphabetical) as base: `tr` base = "Control",
  `momedu`, `hfiacat` etc. — match bases in Stata (`ib(first)`/`ib#.`).
- **Seeds**: `_common.R:3` `set.seed(34729)`; chunks use `set.seed(4197)`,
  `569`, `983` (06-sl3.Rmd) and `111` (08-tmle3mopttx.Rmd:461); R's RNG cannot
  be reproduced. All random splits (folds, row samples) are drawn in
  Python and exported.
- **ARIMA**: R `arima()` default method "CSS-ML"; Stata `arima` is exact
  ML via the Kalman filter. Use exact ML on both sides.
- **Packages**: `forecast`, `randomForest`, `ranger`, `xgboost`,
  `hal9001`, `haldensify`, `earth`, `polspline` — none has a Stata
  counterpart; sklearn stand-ins are fine but not parity.

## StatsPAI gaps found while planning

- `sp.tmle` handles binary treatment only: no multi-arm treatment-specific
  means (`tmle_TSM_all`) or delta-method contrasts between them.
- No TMLE for the value of an estimated optimal treatment rule
  (tmle3mopttx), resource-constrained rules, or rule-based variable importance.
- No tmle3shift-style TMLE with a conditional density estimator for
  continuous treatments (StatsPAI has `sp.lmtp`, density-ratio based);
  no MSM over a grid of shifts.
- No TMLE/one-step for natural direct/indirect effects (tmle3mediate);
  check `sp.mediation_decompose` before filing.
- Super Learner: no discrete-SL selector option seen in
  `sp.super_learner` signature; no SL permutation variable importance;
  no screeners; no learners for earth/polspline/bayesglm.
- No origami-style fold constructors beyond `sp.kfold_split`
  (LOO, Monte Carlo, bootstrap, rolling-origin, rolling-window folds).

## Suggested order

1. ch03 (S) and ch05 (M): deterministic, all ✅ except the RF and fold
   displays; sets up fold export to Stata.
2. ch07 deterministic core (M): the hand-coded TMLE do-file is the key
   reusable piece (also used in ch09 ex9_3).
3. ch06 (L): long, mostly 🎲; port the ✅ GLM/imputation pieces first.
4. ch09 (M), ch10 (M): parametric cores ✅, ML parts 🎲/⛔.
5. ch08 (S as a documented ⛔ chapter plus ex8_5), ch11 optional (S).
Overall: L (because of chapter 6 and the number of ⛔ write-ups).
