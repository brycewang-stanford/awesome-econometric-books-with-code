# Porting plan: Molak, *Causal Inference and Discovery in Python* (Packt, 2023)

Status: done (2026-12-08). 12 chapter scripts (ch01–03, ch05–11, ch13–14),
43 Stata-comparable results, all ✅ (see `parity/PARITY.md`). Deviations
from this plan:
- The causal-discovery chapters could not be checked against the book's
  saved outputs: their data come from gCastle's generators, which are not a
  dependency, so the port simulates from the printed true DAG with its own
  seed. Stata instead checks the Fisher-z partial-correlation tests and the
  LiNGAM weights; graphs and metrics are shown only.
- Chapters 5–8 set no seed; the port seeds its own draws (45). Chapter 2's
  Spearman outputs (c13–c18) are not reproducible from the notebook code.
- `sp.refute` exists (placebo treatment, random common cause, data subset),
  so the refuters are run (shown, not compared); `sp.synth(method="bayesian")`
  covers the Bayesian synthetic control (shown); the classic simplex fit is
  the Stata anchor.
- The meta-learner/DR/DML anchors use the earnings-interaction data
  (Chapter 9) and each Hillstrom e-mail arm against control (Chapter 10)
  with `teffects ra` / `teffects aipw`; LightGBM is replaced by
  scikit-learn's boosting (no new dependency).
- The Chapter 11 script is `ch11_text_and_synth.py`; TARNet, SNet,
  CausalBERT and DECI are not covered.

Original plan (kept for reference): The book is already in Python (NumPy, statsmodels,
DoWhy, EconML, LightGBM, gCastle, causal-learn, Causica, CausalPy). The
port replaces those libraries with StatsPAI where StatsPAI has the
method. **Most of the book cannot be checked against Stata:** causal
discovery (Chapters 13–14), the LightGBM-based meta-learners and DML
(Chapters 9–10) and the deep-learning estimators (Chapter 11.1) have no
Stata counterpart. Stata parity is planned for the regression, matching
and weighting examples (Chapters 1–3, 5–9) and for linear "anchor"
versions of the Chapter 9–10 estimators. Causal discovery is instead
checked against **the book's own saved notebook outputs** (the
notebooks in `original/` are stored with their outputs), which is a
Python-to-Python check. Mark it that way; never present it as Stata parity.

## Scope

- Book's code: Jupyter notebooks `original/Chapter_NN.ipynb` for
  Chapters 1–11, 13, 14 (Chapter 11 has `Chapter_11.1` and
  `Chapter_11.2`; Chapters 12 and 15 have no code). Extras:
  `Extras_01__DGPs.ipynb` (builds the CSVs), `Extras_02__Additional_computations.ipynb`
  (4 cells, IPW on the drug data), `EXP -- Chapter_09.ipynb` (an
  experimental variant of Ch. 9 — ignore), `errata/` (two notebooks; read
  them before porting the cells they correct). Cell numbers below
  ("c13") count **code cells only**, from 1.
- Data module: `cidp_data.py` — `read(name)`, `label_mapping()`,
  `path(name)`. Data read by the notebooks: `ml_earnings` (200 × 3:
  `age, took_a_course, earnings`), `ml_earnings_interaction_train`
  (5,000 × 4: `age, python_proficiency, took_a_course, earnings`) and
  `_test` (100 × 4: `age, python_proficiency, took_a_course, true_effect`;
  no outcome — the true CATE used in Ch. 9 c56), `hillstrom_clean` (64,000 × 15; `treatment` 0/1/2 =
  control / womens_email / mens_email per `label_mapping()`; outcome
  `spend`), `ch_01_drug_data` (4 × 5, the Simpson table; Ch. 9 c17
  rebuilds the 202 individual rows by hand), `manga_processed` (221 × 5),
  `gt_social_media_data` (181 × 5). All other chapters simulate data with
  NumPy.
- Planned scripts: 12 (ch01–ch03, ch05–ch11, ch13, ch14; Chapter 4 is
  graphs only and Chapter 12/15 have no code). About 75 examples:
  about 30 checkable against Stata (✅), about 15 checked only against the
  book's saved outputs or random (🎲), about 30 not comparable (⛔).
- Out of scope: graph drawing (graphviz/networkx), Chapter 4 (graph
  definitions only), CausalBert/TARNet/SNet training (Ch. 11.1, needs
  torch + GPU), DECI training (Ch. 14, Causica).

### Simulated data: this book is the exception

The notebooks draw with NumPy's legacy global RNG (`np.random.seed(45)`,
`SEED = 18`, `SEED = 11`), so **the port can reproduce the book's data
exactly** by calling the same NumPy functions in the same order (check
the NumPy version in `original/causal_book_py39_cuda117.yml`; the legacy
`RandomState` stream is stable across versions). Write the draws to CSV
for Stata. These examples are then ✅ against Stata *and* reproduce the
book's printed numbers. Where gCastle's `IIDSimulation` / `DAG.scale_free`
generate the data (Ch. 13, 14), reproducing them needs gCastle's code;
either add `gcastle` as an optional dependency for the data step only, or
port its two generator functions (read them in the installed package, do
not execute downloaded notebooks).

## Chapter plan

### ch01_simpson.py — Chapter 1
`original/Chapter_01.ipynb` (6 code cells). c3: `np.random.seed(45)`, b
uniform(100), a = b + .1·U, c = b + .3·U; c4: `stats.pearsonr(a, c)`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex1_1 | Pearson r and p between two children of a confounder | Chapter_01 c3–c4 | `sp.pwcorr(df, ["a","c"])` | `pwcorr a c, sig` | ✅ |

### ch02_ladder.py — Chapter 2 (Pearl's ladder, SCMs)
`original/Chapter_02.ipynb` (18 cells). c3: an SCM class with
`stats.uniform`/`stats.norm` noise and its own seed; c8: `np.random.seed(45)`,
`pearsonr`; c15, c18: `spearmanr`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex2_1 | Interventional vs observational means from the SCM | c3–c7 | NumPy (port the class) | `summarize` on the CSV | ✅ |
| ex2_2 | Pearson correlations | c8 | `sp.pwcorr` | `pwcorr, sig` | ✅ |
| ex2_3 | Spearman correlations | c15, c18 | `sp.spearman` | `spearman` | ✅ |

### ch03_regression.py — Chapter 3 (regression, graphs)
`original/Chapter_03.ipynb` (23 cells). c3–c4: N=5,000, y = 1.12 + 0.93X
+ 0.5ε, `sm.OLS`; c8: reverse regression; c15–c17: fork/collider SCM
(N=1,000) with OLS with/without the collider; c21–c22: SCM with x².

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex3_1 | OLS y on X | c3–c4 | `sp.regress("y ~ X", data=df)` | `regress y X` | ✅ |
| ex3_2 | Reverse regression X on y | c8 | `sp.regress` | `regress` | ✅ |
| ex3_3 | OLS with and without the collider b | c15–c17 | `sp.regress` ×2 | `regress` ×2 | ✅ |
| ex3_4 | OLS with a quadratic term | c21–c22 | `sp.regress` | `regress` | ✅ |

### ch05_forks_colliders.py — Chapter 5
`original/Chapter_05.ipynb` (17 cells): three `sm.OLS(c, X)` fits on
simulated chain / fork / collider data (c9, c13, c17).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex5_1, ex5_2, ex5_3 | OLS of c on (a, b) for the chain, fork, collider | c9, c13, c17 (data generated in the preceding cells) | `sp.regress` | `regress` | ✅ |

### ch06_do_calculus.py — Chapter 6 (back-door, front-door)
`original/Chapter_06.ipynb` (36 cells). c19: SCM class (truncnorm and
normal noise, own seed); c22–c23: naive vs experimental
`LinearRegression`; c27–c28: front-door by two regressions (z on x, y on
x and z); c30–c32: another SCM.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex6_1 | Naive OLS of Y on X (observational) | c22 | `sp.regress` | `regress` | ✅ |
| ex6_2 | OLS on interventional data | c23 | `sp.regress` | `regress` | ✅ |
| ex6_3 | Front-door effect = coef(z~x) × coef(y~z\|x) | c27–c28 | two `sp.regress` fits and the product (`sp.front_door(data, y, treat, mediator)` exists but integrates over a mediator model with bootstrap SEs — use it only if its point estimate equals the linear product, and say so) | two `regress` + `nlcom` | ✅ |
| ex6_4 | Regressions on the second SCM | c32 | `sp.regress` | `regress` | ✅ |

### ch07_dowhy.py — Chapter 7 (the DoWhy four steps)
`original/Chapter_07.ipynb` (34 cells). c4–c5: `GPSMemorySCM`, 1,000
draws (X, Z, Y); c11: `frontdoor.two_stage_regression`; c12:
`data_subset_refuter`; c21: `backdoor.econml.dml.DML`; c22:
`backdoor.linear_regression`; c23: `random_common_cause`; c25:
`placebo_treatment_refuter`; c32: `gcm.fit` (DoWhy GCM).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex7_1 | Front-door two-stage regression | c11 | two `sp.regress` (see ex6_3) | two `regress` + `nlcom` | ✅ |
| ex7_2 | Back-door linear regression | c22 | `sp.regress` | `regress` | ✅ |
| ex7_3 | DML (EconML `DML` with the notebook's learners) | c21 | `sp.dml(df, "Y", "X", [...], model_y=, model_d=)` | none for the same learners (`xporegress` uses lasso) | ⛔ (🎲 vs the book's saved output) |
| ex7_4 | Refuters: data subset, random common cause, placebo treatment | c12, c23, c25 | no StatsPAI refuter API found (gap) | none | ⛔ |
| ex7_5 | GCM fit / counterfactuals | c32 | none | none | ⛔ |

### ch08_dml_vs_lr.py — Chapter 8 (confounding, DML vs LR)
`original/Chapter_08.ipynb` (24 cells). c5: DoWhy with
`backdoor.econml.dml.DML` and `backdoor.linear_regression`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_1 | Linear regression estimate | c5 | `sp.regress` | `regress` | ✅ |
| ex8_2 | DML estimate (LassoCV / LinearRegression nuisances — read c1/c5) | c5 | `sp.dml(..., model_y=LassoCV(...), model_d=...)` | `xporegress` uses its own lasso and folds | ⛔ / 🎲 |

### ch09_ml_estimators.py — Chapter 9 (matching, IPW, meta-learners, DR, DML)
`original/Chapter_09.ipynb` (74 cells). Data: `ml_earnings` (c4),
the drug data rebuilt in c17 (202 rows: gender, clot, drug),
`ml_earnings_interaction_train/test` (c22), `hillstrom_clean` (c59).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex9_1 | Naive difference in means of earnings by `took_a_course` | c8 | `sp.difference_in_means(df, "earnings", "took_a_course")` | `regress earnings took_a_course` | ✅ |
| ex9_2 | DoWhy `backdoor.distance_matching`, ATE, Minkowski p=2 on `age` | c13 | `sp.match(df, "earnings", "took_a_course", ["age"], method="nearest", ...)` (check ATE/replacement/ties options) | `teffects nnmatch (earnings age) (took_a_course), ate metric(euclidean)` | ⚠️ expected: Stata keeps all ties (`age` is discrete), DoWhy/sklearn picks one neighbour. Compare; document ties |
| ex9_3 | IPW on the Simpson drug data (`backdoor.propensity_score_weighting`) | c17–c18; also Extras_02 c3 | `sp.ipw(drug_data, "clot", "drug", ["gender"], normalize=?)` — match DoWhy's default weighting scheme (read DoWhy's `PropensityScoreWeightingEstimator` default before porting) | `teffects ipw (clot) (drug gender, logit), ate` (normalized weights) | ✅ if the weighting schemes match; else ⚠️ with the formula difference written out |
| ex9_4 | S-learner (LGBM, 500 trees, depth 10) ATE and CATE on the interaction data | c30, c40 | `sp.metalearner(df, "earnings", "took_a_course", [...], learner="s", outcome_model=LGBMRegressor(...))` (`learner` accepts "s", "t", "x", "r", "dr") | none | ⛔ (compare to the saved output: LightGBM is deterministic given data and params) |
| ex9_5 | T-learner (LGBM) | c44 | `learner="t"` | none | ⛔ (saved output) |
| ex9_6 | X-learner (LGBM, with/without propensity model) | c49–c55 | `learner="x"` | none | ⛔ (saved output) |
| ex9_7 | Refuters for the S-learner | c32, c34 | gap | none | ⛔ |
| ex9_8 | DR-learner on Hillstrom (LogisticRegression + LGBM 1,000 trees) | c62 | `sp.metalearner(learner="dr", ...)` | none | ⛔ (saved output; cross-fitting folds are random) |
| ex9_9 | LinearDML on Hillstrom (LGBM nuisances) | c67 | `sp.dml(...)` | none | ⛔ |
| ex9_10_ra | (Added anchor) T-learner with OLS outcome models = regression adjustment, interaction data | — | `sp.metalearner(learner="t", outcome_model=LinearRegression())` | `teffects ra (earnings age python_proficiency) (took_a_course), ate` | ✅ |
| ex9_11_aipw | (Added anchor) AIPW with logit + OLS, no cross-fitting, Hillstrom, each email vs control | — | `sp.aipw(d01, "spend", "treat", X, cross_fit=False)` | `teffects aipw (spend X) (treat X, logit)` | ✅ |

Hillstrom covariates: all columns except `visit, conversion, spend,
treatment`; Ch. 10 c45 drops `zip_code__urban` and `channel__web`
(dummy-trap); do the same in the anchors.

### ch10_econml_uplift.py — Chapter 10 (EconML estimators, uplift on Hillstrom)
`original/Chapter_10.ipynb` (77 cells). c5: interaction data; c13:
`LinearDRLearner`; c18: `DRLearner` with LGBM final; c22, c27, c33:
`LinearDML` (c32 tunes LGBM by 10-fold `GridSearchCV`); c38:
`CausalForestDML`. c43–c77: Hillstrom, 3 arms, outcome `spend`
(c50), randomisation checks (c49–c56, c56 has a 10,000-draw permutation
loop), six models (c65–c67: S, T, X, DR, LinearDML, CausalForestDML
with `cv=5`), uplift by decile (c70–c71), expected response (c72),
`effect_interval` for LinearDML (c75–c77).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_1 | LinearDRLearner ATE/CATE coefficients | c13 | `sp.metalearner(learner="dr", cate_model=LinearRegression())` (check) | none | ⛔ (saved output) |
| ex10_2 | DRLearner / LinearDML / CausalForestDML on the interaction data | c18–c38 | `sp.metalearner`, `sp.dml`, `sp.causal_forest` | none | ⛔ |
| ex10_3 | Arm shares P(T=t) and covariate balance on Hillstrom | c49–c55 | pandas; `sp.tab` | `tab treatment` | ✅ |
| ex10_4 | Permutation band for agreement (10,000 draws) | c56 | NumPy with the notebook's global seed state | none needed | 🎲 (reproduces the saved output only if the RNG state matches — note) |
| ex10_5 | Mean `spend` by arm; variance of `spend` in arm 1 | c59–c60 | pandas | `tabstat spend, by(treatment) stat(mean var)` | ✅ |
| ex10_6_dim | (Added anchor) arm effects on `spend` | — | `sp.regress("spend ~ C(treatment)", data=h, vce="hc1")` | `regress spend i.treatment, vce(robust)` | ✅ |
| ex10_7 | Six models, uplift by decile, expected response | c65–c74 | `sp.metalearner`, `sp.dml`, `sp.causal_forest`; deciles in pandas; `sp.cate_gain_curve` may cover the uplift curve (check) | none | ⛔ |
| ex10_8 | LinearDML effect intervals | c75–c77 | `sp.dml` CIs | none | ⛔ |

### ch11_text_and_synth.py — Chapter 11 (two notebooks)
`original/Chapter_11.1.ipynb` (27 cells; `SEED = 18`): EconML S/X/DR/
CausalForest learners on a synthetic set (c8), TARNet (c10), SNet (c15),
CausalBert on `manga_processed` (c19–c27; `df.sample(frac=1)` at c20).
`original/Chapter_11.2.ipynb` (10 cells): CausalPy `SyntheticControl`
with `WeightedSumFitter` (Bayesian, PyMC) on `gt_social_media_data`
(daily, 181 rows: `date, twitter, linkedin, tiktok, instagram`).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex11_1 | Meta-learners on the synthetic set | 11.1 c8 | `sp.metalearner` | none | ⛔ |
| ex11_2 | TARNet, SNet, CausalBert | 11.1 c10–c27 | no StatsPAI function (deep-learning CATE / text) | none | ⛔ (gap; low priority) |
| ex11_3 | Bayesian synthetic control (treated unit and intervention date as in 11.2 c8) | 11.2 c3–c10 | `sp.synth(df_long, outcome=, unit=, time=, treated_unit=, treatment_time=, method=...)` — check whether a Bayesian/weighted-sum method exists; the classic method gives a point estimate only | none for the Bayesian model | 🎲 (posterior) |
| ex11_4_classic | (Added anchor) classic synthetic control weights on the same pre-period | — | `sp.synth(..., method="classic")` | `synth` (installed) with the pre-period outcomes as predictors | ⚠️ expected: both solve nested V/W optimisations; compare W and the post-period gap, record tolerance |

### ch13_discovery.py — Chapter 13 (causal discovery with gCastle)
`original/Chapter_13.ipynb` (79 cells; `SEED = 18`). Data: c4/c7
`DAG.scale_free(n_nodes=10, n_edges=17)` + `IIDSimulation(n=10000,
linear, gauss)`; c21 four-variable PC example (N=1,000, NumPy); c28
categorical data (binomial); c40 nonlinear pair; c51 Gaussian vs
uniform pairs; c57 LiNGAM example (uniform noise); c72 benchmark DAG
(10 nodes, 15 edges) with linear-gauss, linear-exp, nonlinear-quadratic
data.

There is no Stata counterpart for anything in this chapter. The check
is: StatsPAI's learned graph vs **the adjacency matrix / MetricsDAG
values printed in the saved notebook** (same data, since the data are
reproducible). Expect differences where implementations differ (CI test
details, tie-breaking, thresholds): report SHD/F1 for both.

| Example id | What | Original | StatsPAI | Parity |
|---|---|---|---|---|
| ex13_1_pc | PC on the 10-node linear-Gaussian data; MetricsDAG (FDR, TPR, SHD, F1) | c9–c25 | `sp.causal_discovery(df, method="pc")` → `sp.pc_algorithm` | ⛔ Stata; vs saved output |
| ex13_2_pc_variants | PC stable / parallel; χ² and Cressie–Read CI tests on categorical data | c26–c33 | `sp.pc_algorithm(df, ci_test=...)` (has Fisher-z and categorical tests; check for χ² and Cressie–Read by name; no stable/parallel variant option in the signature → gap) | ⛔ |
| ex13_3_ges | GES with BIC | c36 | `sp.ges(df)` | ⛔ |
| ex13_4_anm | ANM (nonlinear, HSIC) with a GAM helper | c39–c48 | no StatsPAI ANM (gap) | ⛔ |
| ex13_5_lingam | ICA-LiNGAM and DirectLiNGAM | c54–c65 | `sp.lingam(df)` (check which variant) | ⛔ |
| ex13_6_notears | NOTEARS (and nonlinear), GOLEM benchmark across three data sets | c68–c75 | `sp.notears(df, lambda1=, w_threshold=)`; no GOLEM / NOTEARS-nonlinear (gap) | ⛔ |
| ex13_7_priori | PC with required edge (7→3) and forbidden edges (0,9), (8,6) | c76–c79 | `sp.pc_algorithm(df, required=[...], forbidden=[...])` (arguments exist in 1.47.0) | ⛔ Stata; vs saved output |
| ex13_8_dagcheck | `check_if_dag` via trace(expm(A∘A)) − d | c68 | NumPy/scipy | ✅ arithmetic (no Stata needed; Mata `matexpsym` is for symmetric matrices only — skip Stata) |

### ch14_advanced_discovery.py — Chapter 14 (DECI, FCI)
`original/Chapter_14.ipynb` (32 cells; `SEED = 11`). c6:
`DAG.scale_free(4 nodes, 6 edges)` + `IIDSimulation(5000, nonlinear,
mim)`; c9–c22: DECI training (Causica, torch); c24: confounded data
(NumPy); c27: causal-learn `fci(..., independence_test_method='kci')`;
c31: `fci(..., 'fisherz')`.

| Example id | What | Original | StatsPAI | Parity |
|---|---|---|---|---|
| ex14_1_deci | DECI | c9–c22 | no StatsPAI function | ⛔ (gap; low priority) |
| ex14_2_fci_kci | FCI with KCI test | c27 | `sp.fci(df, ci_test=...)` — check whether "kci" is offered; else gap | ⛔ vs saved output |
| ex14_3_fci_fisherz | FCI with Fisher-z | c31 | `sp.fci(df, ci_test="fisherz")` | ⛔ Stata; vs saved PAG |

## Book-specific pitfalls

- **Code-cell numbering**: the cNN numbers above count code cells from 1
  and skip markdown cells. Re-count if the notebook is re-saved.
- **Reproducing the book's draws**: keep the exact call order of
  `np.random.*` after each `np.random.seed(...)`; any extra draw
  (e.g. a plotting jitter) shifts the stream. SCM classes in Ch. 2, 6, 7
  reseed inside `sample()` with their own `random_seed` attribute.
- **DoWhy defaults** hide choices: `distance_matching` (number of
  neighbours, with replacement, ATE = mean of ATT and ATC weighted by
  group sizes), `propensity_score_weighting` (weighting scheme,
  propensity model = sklearn `LogisticRegression` with **L2 penalty C=1
  by default** — not the MLE logit). For ✅ against Stata, fit an
  unpenalized logit on the StatsPAI side and say the book's estimate used
  a penalized one.
- **sklearn `LogisticRegression()`** is L2-penalized in every chapter
  that uses it (Ch. 8–10 propensity models). Stata `logit` is not. The
  anchors must use unpenalized logit on both sides.
- **LightGBM** results are deterministic for fixed data and parameters on
  one machine, but vary with thread count and version: compare to the
  saved outputs with a loose tolerance and call it ⛔ for parity.
- **Hillstrom arms**: `treatment` 0 = control, 1 = womens_email,
  2 = mens_email (`label_mapping()`); the book's binary analyses use one
  email vs control — subset accordingly.
- **gCastle `MetricsDAG`** counts undirected edges in a particular way
  (Ch. 13 c17 helper `get_n_undirected`); reproduce the metric code
  before comparing SHD/F1.
- **Environment**: `original/causal_book_py39_cuda117.yml` pins Python
  3.9 and the library versions behind the saved outputs; do not install
  it in the repository's `.venv`.

## StatsPAI gaps found while planning

- ~~No refutation API~~ — `sp.refute` covers them (checked during the port).
- No DoWhy-style GCM (fit an SCM, sample interventions/counterfactuals).
- Causal discovery: no ANM, no GOLEM, no nonlinear NOTEARS, no DECI;
  check `sp.pc_algorithm` (`ci_test` default "fisherz") for stable/parallel
  variants and χ²/G²/Cressie–Read CI tests; check `sp.fci` for the KCI test.
  (Background knowledge is supported in `sp.pc_algorithm` only, not in
  `sp.fci`; both have only the Fisher-z test.)
- No deep CATE estimators (TARNet, SNet, CausalBert) — low priority.
- ~~No Bayesian synthetic control~~ — `sp.synth(method="bayesian")`
  (Dirichlet prior, Metropolis–Hastings).
- Uplift-by-decile / expected-response helpers for multi-arm uplift
  models — check `sp.cate_gain_curve` first.

## Suggested order

1. ch01, ch02, ch03, ch05, ch06 (S each): reproducible NumPy data,
   OLS/correlations, all ✅ — also proves the RNG reproduction.
2. ch07, ch08 (S each): ✅ regressions, ⛔ refuters/DML documented.
3. ch09 (M): matching and IPW (⚠️ ties and penalized logit explained),
   anchors ✅, LightGBM learners vs saved outputs.
4. ch10 (M): Hillstrom descriptives and anchors ✅; models ⛔.
5. ch13 (L): data generators + discovery methods vs saved outputs.
6. ch14 (S), ch11 (M: synthetic-control anchor; deep models documented).
Overall: M (L if the gCastle data generators must be ported).
