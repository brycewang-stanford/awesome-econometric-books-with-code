# Porting plan: McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.)

Status: done (2026-12-08, StatsPAI 1.47.0): 99 compared, 75 ✅, 5 ⚠️,
6 ❌, 13 🎲 (see `parity/PARITY.md` and the book's README). Where the port
departs from the plan below:

- ch12 and ch13 are separate scripts; ch12 compares only the grid
  posterior (the Bayes-factor tests have no StatsPAI or Stata counterpart).
- Covered although planned as gaps: CFA/SEM (`sp.path_analysis`, ex9_4–6),
  the Brant test (`OrderedResult.brant_test`, ex7_5 ❌ in 1.47.0, fixed on
  main) and the PH test (`CoxResult.ph_test(method="approx")` against
  `estat phtest`, ex10_4).
- Bayesian models run on NumPy subsamples (`hrpa_data.DRAWS`) with N(0,
  10,000) priors on both sides; StatsPAI's other priors are written out in
  the do-files. ex13_4 is the standardised model; the update model is
  ex13_5 and the conjugate anchor ex13_6. Bayesian NB (ex14_6) and mixed
  logit (ex14_7) are compared; the categorical, acat and Cox models are not.
- ex8_8 (statsmodels GLM NB) and the frailty models (ex10_5–6) are not
  ported; the correlation and logistic power (ex11_3, ex11_5 of the plan)
  are gaps, and the plan's ex11_4 is ex11_5 here.

Original plan (kept for reference): the book teaches standard regression models (OLS,
logit, multinomial, ordinal, count, mixed, CFA/SEM, survival, power,
Bayesian) on small HR data sets, in R with some Python sections. Almost
everything outside the Bayesian chapters is a textbook MLE that Stata 18
reproduces exactly, so this is one of the most checkable books in the
repository.

## Scope

- Book's code: R (main) and Python (a section at the end of most
  chapters, statsmodels/lifelines/bambi/pingouin), in Quarto chunks in
  `original/<chapter>.qmd`. Chapter order from
  `original/_quarto-html.yml`; numbered chapters (unnumbered front matter
  index/foreword/introduction excluded):

  | No. | File | Title |
  |---|---|---|
  | 1 | importance.qmd | The Importance of Regression in People Analytics (no code) |
  | 2 | basic_r.qmd | The Basics of the R Programming Language |
  | 3 | primer_stats.qmd | Statistics Foundations |
  | 4 | linear_regression.qmd | Linear Regression for Continuous Outcomes |
  | 5 | binomial_logistic_regression.qmd | Binomial Logistic Regression |
  | 6 | multinomial_regression.qmd | Multinomial Logistic Regression |
  | 7 | ordinal_regression.qmd | Proportional Odds Logistic Regression |
  | 8 | poisson_nb.qmd | Poisson / negative binomial / zero-inflated |
  | 9 | hierarchical_data.qmd | Mixed models; CFA and SEM |
  | 10 | survival_analysis.qmd | Survival analysis |
  | 11 | power_tests.qmd | Power analysis |
  | 12 | bayesian_inference.qmd | Bayesian inference |
  | 13 | bayesian_linear_regression.qmd | Bayesian linear regression |
  | 14 | other_bayesian_regression.qmd | Other Bayesian regression models |
  | 15 | causal_inference.qmd | Causal inference |
  | 16 | further.qmd | Further exercises (data descriptions, no code) |

  Confirm the numbers against the online book's table of contents before
  naming the scripts; the table above follows `_quarto-html.yml`.
- Data module: `hrpa_data.py` — `read(name)`, `names()`. Sizes as read:
  `salespeople` 351 × 4 (has NAs), `ugtests` 975 × 4, `Galton` 898 × 6,
  `charity_donation` 354 × 8, `health_insurance` 1,453 × 6, `managers`
  571 × 13, `soccer` 2,291 × 7, `absenteeism` 865 × 4, `complaints`
  376 × 7, `speed_dating` 8,378 × 11, `politics_survey` 2,108 × 23,
  `job_retention` 3,770 × 7, `selection` 70 × 5.
- Planned scripts: 13 (ch02–ch15 except ch12 merged into ch13 if short;
  see below). About 90 examples: about 65 checkable against Stata (✅),
  about 12 Monte Carlo (🎲, MCMC and sampling demonstrations), about 13
  not comparable (⛔).
- Out of scope: Chapter 1 and 16 (no estimation), plots (ggplot/plotly),
  R-language tutorials in Chapter 2 beyond the few summary numbers, the
  Python sections where they only repeat the R model (port the R model
  once; mention the Python equivalent in the markdown).

## Chapter plan

### ch02_basics.py — The Basics of the R Programming Language
Original: `original/basic_r.qmd` (salespeople read at lines 255, 693).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex2_1 | `mean(subset(salespeople$sales, sales < 500))` and the piped mean | basic_r.qmd:484–505 | pandas | `summarize sales if sales < 500` | ✅ |
| ex2_2 | `summary(salespeople)` / `str` | basic_r.qmd | `sp.sumstats(d)` | `summarize, detail` | ✅ |

### ch03_statistics.py — Statistics Foundations
Original: `original/primer_stats.qmd`. Data: `salespeople`
(`promoted, sales, customer_rate, performance`; NAs dropped as the R
calls do with `na.rm`/`use = "complete.obs"`). `charity_donation` is used
only in the end-of-chapter exercises (line 706, no code) — skip.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex3_1 | Means, sample variance, SD of sales, promoted, performance | primer_stats.qmd:57–117 | `sp.sumstats` | `summarize` | ✅ |
| ex3_2 | Pearson correlations (sales vs customer_rate, promoted, performance) | :169–189 | `sp.pwcorr(d, ["sales","customer_rate","promoted","performance"])` | `pwcorr ..., sig` | ✅ |
| ex3_3_mc | Sampling distribution of the mean: 10/100/1,000 samples of size 50/100/150, `set.seed(123)` | :213–245 | NumPy, fixed seed | Stata reads the sampled indices | 🎲 PARITY_MC |
| ex3_4 | 95% CI for mean customer_rate from a sample of n (`set.seed(123)`, `sample(custrate, n)`) using `qt(0.975, n-1)` | :281–316 | draw the sample index in Python → `sp.ttest(d_sample, "customer_rate")` | Stata reads the index; `ci means customer_rate` | 🎲 sample, ✅ given the sample |
| ex3_5 | Welch two-sample t-test sales, performance 4 vs 1 (by hand: diff, SE, df=100.98, CI, p; then `t.test`) | :347–439 | `sp.ttest(d14, "sales", by="performance", unequal=True)` | `ttest sales if inlist(performance,1,4), by(performance) unequal` (Satterthwaite df — `unequal`, not `welch`) | ✅ |
| ex3_6 | `cor.test(sales, customer_rate)`: t, df, p, CI (Fisher z) | :463–475 | `sp.pwcorr` (r, p); CI by Fisher z in NumPy if StatsPAI gives none | `pwcorr, sig`; Fisher-z CI in Mata | ✅ |
| ex3_7 | χ² test of independence, promoted × performance (2×4): expected counts by hand, then `chisq.test` | :488–531 | `sp.tab(d, "promoted", "performance", test=True)` | `tabulate promoted performance, chi2 expected` | ✅ (no continuity correction for tables larger than 2×2) |
| ex3_8 | Spearman ρ and Kendall τ (Python section) | :613–630 | `sp.spearman`, `sp.ktau(d, "sales", "customer_rate")` | `spearman sales customer_rate`; `ktau sales customer_rate` (report τ-b: scipy's default is τ-b) | ✅ |

### ch04_linear_regression.py — Linear Regression
Original: `original/linear_regression.qmd`. Data: `ugtests`
(`Yr1 Yr2 Yr3 Final`); `d <- head(ugtests[, c("Yr3","Final")], 10)`
(line 138); `Galton` (`read.delim`, line 26, `midHeight = (Father+Mother)/2`).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex4_1 | `lm(Final ~ Yr3, data = d)` on the first 10 rows | linear_regression.qmd:217 | `sp.regress("Final ~ Yr3", data=d10)` | `regress Final Yr3 in 1/10` | ✅ |
| ex4_2 | `lm(Final ~ Yr3 + Yr2 + Yr1)`: coefficients, `confint`, R², F | :337–371 | `sp.regress("Final ~ Yr3 + Yr2 + Yr1", data=ug)` | `regress Final Yr3 Yr2 Yr1` | ✅ |
| ex4_3 | `newmodel`: `Final ~ Yr3 + Yr2`, R², adj. R² | :377–439 | same | same | ✅ |
| ex4_4 | `predict(newmodel, new_students)` with confidence and prediction intervals | :461–486 | `sp.regress` result `.predict` (check that it gives interval SEs; else compute from the vcov) | `predict yhat`, `predict se, stdp`, `predict sf, stdf` + `invttail` | ✅ |
| ex4_5 | Interaction `Final ~ Yr2 + Yr3 + Yr2*Yr3`; prediction at `obs` | :709–770 | `sp.regress("Final ~ Yr2 * Yr3")` | `regress Final c.Yr2##c.Yr3`; `margins, at()` or `predict` | ✅ |
| ex4_6 | Quadratic `Final ~ Yr3 + Yr2 + Yr1 + I(Yr1^2)`, R² | :785–791 | `sp.regress("Final ~ Yr3 + Yr2 + Yr1 + I(Yr1**2)")` | `regress Final Yr3 Yr2 Yr1 c.Yr1#c.Yr1` | ✅ |
| ex4_7 | Galton mid-parent line (fit shown in a figure; columns `Family Father Mother Gender Height Kids`) | :26–36 | `sp.regress("Height ~ midHeight")` | `regress Height midHeight` | ✅ (label: the book only draws it) |

### ch05_binomial_logistic.py — Binomial Logistic Regression
Original: `original/binomial_logistic_regression.qmd`. Data:
`salespeople`; `promoted` as factor, `performance` as **ordered factor**
(lines 198–218); `salespeople_dummies <- makedummies(salespeople)` (line
464) for the full model.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex5_1 | `glm(promoted ~ sales, binomial)`, odds ratios | :339–362 | `sp.logit("promoted ~ sales", data=d)` | `logit promoted sales`; `logit, or` | ✅ |
| ex5_2 | Full model `promoted ~ .` on dummies; coefficients, ORs, `exp(confint)` (profile-likelihood CIs!) | :475–504 | `sp.logit("promoted ~ sales + customer_rate + C(performance)")` | `logit promoted sales customer_rate i.performance` | ✅ coefficients/SE/Wald CI; ⚠️ `confint.glm` gives profile-likelihood CIs — compare Wald CIs and note it |
| ex5_3 | Simpler model `promoted ~ sales + customer_rate` | :517–564 | `sp.logit` | `logit` | ✅ |
| ex5_4 | Pseudo-R²: McFadden, Cox–Snell, Nagelkerke, Tjur (`DescTools::PseudoR2`) | :579–584 | McFadden from the result; others from ll0/ll1 and predictions in NumPy (no StatsPAI function for all four — gap) | `e(r2_p)`; Mata for the others | ✅ |
| ex5_5 | AIC of the three models | :619–625 | result `.aic` | `estat ic` | ✅ |
| ex5_6 | `predict(simpler_model, new_data, type="response")` | :640–641 | `.predict` | `predict p, pr` on appended rows | ✅ |

### ch06_multinomial.py — Multinomial Logistic Regression
Original: `original/multinomial_regression.qmd`. Data: `health_insurance`
(`product` A/B/C, `gender` factor, lines 73–74; reference A, lines
188–191).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex6_1 | Binary logit `product_A ~ age + gender + household + position_level + absent` | :100–115 | `sp.logit` | `logit` | ✅ |
| ex6_2 | Simplified `product_A` model without `absent`, ORs | :153–160 | `sp.logit` | `logit, or` | ✅ |
| ex6_3 | `nnet::multinom(product ~ age + gender + household + position_level + absent)`; z-stats, p-values, ORs | :206–267 | `sp.mlogit("product ~ ...", data=d, base=<index of A>)` | `mlogit product age i.gender household position_level absent, baseoutcome(1)` (encode product so A=1) | ✅ to ~1e-5 (nnet's BFGS stops at `reltol=1e-8`; record ⚠️ if needed) |
| ex6_4 | C vs B coefficients by subtraction | :295–296 | from ex6_3 | `mlogit, baseoutcome(B)` or `lincom` | ✅ |
| ex6_5 | Simpler multinom without `absent`; McFadden R² | :323–356 | `sp.mlogit` | `mlogit`; `e(r2_p)` | ✅ |

### ch07_ordinal.py — Proportional Odds Logistic Regression
Original: `original/ordinal_regression.qmd`. Data: `soccer` (2,291);
`discipline` ordered None < Yellow < Red (lines 108–116); `position,
country, result, level` as factors (lines 122–136). `managers` (571 ×
13) appears only in the exercise text (line 524) — skip.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex7_1 | `polr(discipline ~ n_yellow_25 + n_red_25 + position + country + level + result)`; coefficients, cutpoints, ORs | :218–247 | `sp.ologit("discipline ~ n_yellow_25 + n_red_25 + C(position) + C(country) + C(level) + C(result)")` | `ologit discipline n_yellow_25 n_red_25 i.position i.country i.level i.result` | ✅ (polr's zeta = Stata's /cut; same sign convention) |
| ex7_2 | Simple `polr(discipline ~ n_yellow_25 + n_red_25)` | :308–315 | `sp.ologit` | `ologit` | ✅ |
| ex7_3 | Pseudo-R² (McFadden, Cox–Snell, Nagelkerke) and AIC | :354–356 | as ch05 | as ch05 | ✅ |
| ex7_4 | Two binary logits (yellow+, red) and coefficient differences — informal PO check | :393–427 | `sp.logit` ×2 | `logit` ×2 | ✅ |
| ex7_5 | Brant test of proportional odds (`brant::brant`) | :442–443 | no StatsPAI Brant test (gap; `sp.gologit` exists for the alternative model) | `brant, detail` (installed, spost13) | ⛔ on the StatsPAI side → Stata value recorded |

### ch08_count.py — Poisson, quasi-Poisson, NB, zero-inflated
Original: `original/poisson_nb.qmd`. Data: `absenteeism` (865;
`is_manager` as factor, line 91); `complaints` is exercise-only
(lines 681–698, no code) — skip.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_1 | `glm(days_absent ~ tenure + is_manager + performance_rating, poisson)`, IRRs, `exp(confint)` | :164–205 | `sp.poisson("days_absent ~ tenure + C(is_manager) + performance_rating", data=d, irr=True)` | `poisson days_absent tenure i.is_manager performance_rating, irr` | ✅ (Wald CIs; profile CIs as in ch05) |
| ex8_2 | Quasi-Poisson: same β, SE × √φ (φ = Pearson χ²/df) | :282–304 | `sp.glm(..., family="poisson")` then scale; check for a `scale="x2"` option, else gap | `glm ..., family(poisson) scale(x2)` | ✅ |
| ex8_3 | `MASS::glm.nb`, θ; IRRs | :329–352 | `sp.nbreg(...)` (reports α = 1/θ) | `nbreg ...` (`e(alpha)`) | ✅ β; ⚠️ SEs: glm.nb reports SEs at fixed θ (IRLS), Stata's from the joint ML Hessian — usually ≤1e-4 apart; record |
| ex8_4 | SE comparison table, AIC Poisson vs NB | :369–409 | from results | `estat ic` | ✅ |
| ex8_5 | `predict(absent_nb_model, new_employees, type="response")` | :428–433 | `.predict` | `predict, n` | ✅ |
| ex8_6 | ZIP `zeroinfl(... \| tenure + is_manager + performance_rating, dist="poisson")` | :493–523 | `sp.zip_model` (check signature) | `zip days_absent tenure i.is_manager performance_rating, inflate(tenure i.is_manager performance_rating)` | ✅ (pscl's zero model is logit for Pr(structural zero) — same as Stata) |
| ex8_7 | ZINB, `dist="negbin"` | :552–578 | `sp.zinb(..., inflate=[...])` | `zinb ..., inflate(...)` | ✅ |
| ex8_8 | Python: `smf.glm(..., NegativeBinomial())` | :639–642 | — | — | ⛔ statsmodels' GLM NB fixes α=1; it is not `glm.nb`. Say so in the markdown; do not port as a separate example |

### ch09_hierarchical.py — Mixed models, CFA and SEM
Original: `original/hierarchical_data.qmd`. Data: `speed_dating` (8,378;
the Python section drops NAs, line 249 — R's `glm`/`glmer` drop rows
with NA in the model variables: same sample), `politics_survey` (2,108).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex9_1 | `glm(dec ~ agediff + samerace + attr + intel + prob, binomial)` | :78–82 | `sp.logit` | `logit` | ✅ |
| ex9_2 | Random-intercept logit `glmer(dec ~ ... + (1 \| iid), binomial)` (Laplace) | :95–119 | `sp.melogit(d, "dec", [...], group="iid", nAGQ=1)` | `melogit dec agediff samerace attr intel prob \|\| iid:, intmethod(laplace)` | ✅ (both Laplace; ⚠️ likely 1e-4–1e-5 on variance) |
| ex9_3 | Same two models on `iid ∈ {252, 254, 256}` | :138–155 | as above | `... if inlist(iid,252,254,256)` | ✅ |
| ex9_4 | CFA, 8 factors (`lavaan::cfa`), fit measures, standardized loadings | :340–408 | no StatsPAI CFA/SEM function (`sp.factor` is exploratory; `sp.sem` is the spatial error model) | `sem (Pol -> Pol1 Pol2 Pol3) (Hab -> Hab1 Hab2 Hab3) ..., standardized`; `estat gof, stats(all)` | ⛔ StatsPAI gap; record lavaan and Stata values (they should agree: both ML with N, first-loading = 1) |
| ex9_5 | Revised CFA (dropped items) | :430–442 | none | `sem` | ⛔ (gap) |
| ex9_6 | Full SEM `Overall ~ Pol + ... + Eco` | :458–502 | none | `sem (... ) (Overall <- Pol Hab Loc Env Int Pers Nat Eco)` | ⛔ (gap) |

### ch10_survival.py — Survival analysis
Original: `original/survival_analysis.qmd`. Data: `job_retention`
(3,770; `Surv(event = left, time = month)`); `sentiment_category =
High if sentiment >= 7` (lines 106–110).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex10_1 | KM by gender (`survfit`), survival table | :90–95 | `sp.kaplan_meier(d, "month", "left", group="gender")` | `stset month, failure(left)`; `sts list, by(gender)` | ✅ (survival; CI: R default `conf.type="log"`, Stata log-log — set `conf_type` to match or compare only S(t)) |
| ex10_2 | KM by sentiment category | :104–138 | same | same | ✅ |
| ex10_3 | `coxph(Surv ~ gender + field + level + sentiment)` (Efron ties) | :213–219 | `sp.cox("...", data=d, duration="month", event="left", ties="efron")` (check formula form) | `stcox i.gender i.field i.level sentiment, efron nohr` | ✅ (match the factor base levels: R alphabetical first level) |
| ex10_4 | `cox.zph` PH test | :241 | no StatsPAI Schoenfeld-based PH test found (gap) | `estat phtest, detail` — survival ≥3.0 uses a different (score) test than Stata's; values differ | ⛔ |
| ex10_5 | Shared gamma frailty by field (`frailtypack::frailtyPenal`, penalized splines) | :274–300 | `sp.survival.cox_frailty` exists, but frailtyPenal's spline baseline + penalized likelihood is a different model | `stcox ..., shared(field)` (Cox partial-likelihood frailty) — also different | ⛔ (document all three numbers) |
| ex10_6 | Stratified baseline survival (`frailtyPenal` with `strata`) | :303–315 | none | `stcox, strata()` + `basesurv` (different model) | ⛔ |
| ex10_7 | Python lifelines KM / CoxPH | :354–412 | — | — | (same as ex10_1/ex10_3; no separate example) |

### ch11_power.py — Power analysis
Original: `original/power_tests.qmd` (WebPower).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex11_1 | `wp.t(d=0.5, p=0.8, type="paired")`: n | :64 | `sp.power_ttest(delta=0.5, power=0.8, type="paired")` (check accepted `type` values) | `power pairedmeans` with sd_d=1, or `power onemean 0 0.5, sd(1) power(0.8)` | ✅ (WebPower and Stata both iterate on the noncentral t) |
| ex11_2 | Power at n=40 and over a grid of n | :71–125 | same | `power onemean 0 0.5, sd(1) n(...)` | ✅ |
| ex11_3 | `wp.correlation(n, r=0.3)` | :135–143 | `sp.power(design=...)` — check for a correlation design; else gap | `power onecorrelation 0 0.3, n(...)` (Fisher z) | ✅ if both use Fisher z; ⚠️ otherwise (WebPower's `wp.correlation` uses an exact/arctanh approximation — check its source) |
| ex11_4 | `wp.regression(n, p1, f2)` | :166–176 | `sp.power_ols(n, effect_size, n_covariates=)` | `power rsquared` (`ncovariates`, `r2`; convert f² = R²/(1−R²)) | ✅ |
| ex11_5 | `wp.logistic(...)` | :201–214 | check `sp.power` designs; likely none | no built-in Stata command (`powerlog` SSC not installed) | ⛔ |

### ch12_ch13_bayesian.py — Bayesian inference and Bayesian linear regression
Original: `original/bayesian_inference.qmd`,
`original/bayesian_linear_regression.qmd`. Data: `salespeople`, `ugtests`.
Split into two scripts if the porter prefers (`ch12_...`, `ch13_...`).

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex12_1 | `BayesFactor::ttestBF(sales ~ performance)` (JZS Bayes factor), one-tailed variant | bayesian_inference.qmd:545–680 | `sp.bayes_factor` compares fitted models (check whether it offers the JZS t-test; likely not → gap) | none | ⛔ |
| ex12_2 | Conjugate-prior examples worked by hand (beta-binomial etc.) in the chapter text | bayesian_inference.qmd | NumPy/scipy | Mata closed form | ✅ (read the chunks; port only closed forms) |
| ex13_1 | `brm(Final ~ Yr1 + Yr2 + Yr3, gaussian)` with brms default priors | bayesian_linear_regression.qmd:119–140 | `sp.bayes_regress("Final ~ Yr1 + Yr2 + Yr3", data=ug, draws=, seed=)` — priors differ from brms defaults (student_t intercept, flat b) | `bayes, rseed(): regress Final Yr1 Yr2 Yr3` with `prior({Final:}, flat)` | 🎲 (posterior means within MC error; not ✅) |
| ex13_2 | Informative prior on Yr1 (`prior(normal(0, 0.1), class=b, coef=Yr1)` — read the exact values at :206–225) | :220–230 | `sp.bayes_regress(..., prior_mean=, prior_var=)` | `bayes, prior({Final:Yr1}, normal(0, 0.01))` | 🎲 |
| ex13_3 | `Final ~ Yr2` simple model; standardized model; updated model | :375–700 | same | same | 🎲 |
| ex13_4 | Conjugate normal model (exact posterior) | — | `sp.bayes_regress(model="conjugate")` | Mata closed form | ✅ (added: the one exactly checkable Bayesian number; label as not in the book) |

### ch14_other_bayesian.py — Other Bayesian regression models
Original: `original/other_bayesian_regression.qmd` (`brms.seed = 123`
line 65, `set.seed(123)` line 103). brm models: logit (:118), categorical
(:230), cumulative (:373), adjacent-category (:411), Poisson (:459),
negative binomial (:513), mixed logit (:602), Cox with censoring
`month | cens(1 - left) ~ ...` (:660).

| Example id | StatsPAI | Stata | Parity |
|---|---|---|---|
| ex14_1 logit | `sp.bayes_regress(..., model="logit")` | `bayes: logit` | 🎲 |
| ex14_2 categorical | `sp.bayes_mnprobit` is probit, not logit — no Bayesian multinomial logit (gap) | `bayes: mlogit` | ⛔ |
| ex14_3 cumulative / ex14_4 acat | none (gap) | `bayes: ologit` for cumulative only | ⛔ |
| ex14_5 Poisson, ex14_6 NB | `sp.bayes_regress(model="poisson"/"negbin"…)` (check exact names in the docstring) | `bayes: poisson`, `bayes: nbreg` | 🎲 |
| ex14_7 mixed logit | `sp.bayes_mixed(..., family=)` (check that logit is offered) | `bayes: melogit` | 🎲 |
| ex14_8 Bayesian Cox (brms `cox` family) | none | none (`bayes:` does not support `stcox`) | ⛔ |

Each 🎲 row: report posterior means/SDs from both, with the MC error, and
the MLE counterpart (✅) as a sanity anchor.

### ch15_causal_inference.py — Causal inference
Original: `original/causal_inference.qmd`. Simulations at lines 270
(`set.seed(123)`) and 398 (`set.seed(567)`) — read them; draw in Python.
Data: `selection` (70 × 5: `GPA, Test, Pres, Int, Hire`).
Models are Bayesian logits (`brm(..., bernoulli())`): naive
`Hire ~ Test` (:487), all controls `Hire ~ GPA + Int + Pres + Test`
(:764), DAG-based `Hire ~ Test + GPA` (:814); posterior
`P(b_Test > 0)` (:541, :871). DAG with ggdag/dagitty (:641).

| Example id | What | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| ex15_1_sim / ex15_2_sim | Simulated confounding / collider examples | NumPy (CSV to Stata), `sp.regress` | `regress` on the same draws | 🎲 draws, ✅ given the draws |
| ex15_3 | Naive, all-controls and DAG-adjusted models — Bayesian | `sp.bayes_regress(..., model="logit")` | `bayes: logit` | 🎲 |
| ex15_3_mle | The same three as MLE logits (anchor, label as added) | `sp.logit` | `logit` | ✅ |
| ex15_4 | Adjustment set from the DAG (`dagitty::adjustmentSets`) | `sp.dag(...)` (check it returns adjustment sets) | none | ⛔ (no Stata) |

## Book-specific pitfalls

- **Factor coding**: R's first level (alphabetical) is the base. Ordered
  factors in R formulas use *polynomial* contrasts — the book avoids
  this in ch05 by `makedummies`; if any model uses an ordered factor
  directly as a regressor, reproduce `contr.poly` or the numbers will not
  match.
- **`relevel(product, ref = "A")`** in ch06 — set the base outcome
  explicitly in both StatsPAI (`base=`) and Stata (`baseoutcome()`).
- **Profile vs Wald CIs**: `confint()` on a `glm` gives profile-likelihood
  intervals (MASS); Stata and StatsPAI give Wald. Compare Wald; mention
  the book's profile CI in the markdown.
- **Missing values**: `salespeople` has NAs; `glm` uses complete cases of
  the model variables; `mean(..., na.rm=TRUE)` per variable. Match the
  sample per example (`e(N)` check).
- **glm.nb SEs** (see ex8_3) and **nnet::multinom tolerance** (ex6_3) may
  need ⚠️ at 1e-4–1e-5; explain in PARITY_NOTES rather than loosening
  everything.
- **KM confidence intervals**: R `survfit` default `conf.type="log"`;
  Stata `sts list` uses log-log; StatsPAI default `conf_type="log-log"`.
- **Cox ties**: `coxph` default Efron; Stata default Breslow — pass
  `efron`.
- **Bayesian chapters**: brms (Stan NUTS) default priors are not Stata's
  or StatsPAI's defaults. Results agree only up to prior and MC error:
  🎲, never ✅. Give the exact priors used on each side in the notes.
- **Seeds**: `set.seed(123)` (primer_stats.qmd:213, 282;
  causal_inference.qmd:270), `set.seed(567)` (causal_inference.qmd:398),
  `brms.seed = 123`. R streams are not reproducible in NumPy: draw in
  Python, share via CSV.
- **Stata packages**: `brant` (spost13) is installed; `powerlog` is not.

## StatsPAI gaps found while planning

- No CFA / SEM (lavaan-style measurement and structural models).
- No Brant test of proportional odds after `ologit`.
- No Schoenfeld-residual PH test (`cox.zph` / `estat phtest`).
- No pseudo-R² set (Cox–Snell, Nagelkerke, Tjur) helper — only McFadden
  is standard.
- No profile-likelihood CIs for GLMs.
- Quasi-Poisson scale option in `sp.glm` — check; file if absent.
- Power: check for correlation and logistic-regression power designs in
  `sp.power`; file what is missing.
- Bayesian: no JZS Bayes-factor t-test; no Bayesian multinomial logit,
  cumulative or adjacent-category ordinal models; no Bayesian Cox model.
- Shared frailty with spline baseline hazard (frailtypack) — low priority.

## Suggested order

1. ch03, ch04, ch05 (S each): plain MLE/OLS, all ✅.
2. ch06, ch07, ch08 (M each): mlogit/ologit/count models; ⚠️ tolerances.
3. ch10 (M), ch09 mixed-model part (S), ch11 (S).
4. ch09 CFA/SEM as documented gaps with Stata values (S).
5. ch13, ch14, ch15 (M each): Bayesian 🎲 with MLE anchors; ch12 (S).
6. ch02 (S).
Overall: M.
