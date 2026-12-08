# Porting plan: Rosenbaum, *An Introduction to the Theory of Observational Studies* (2025)

Status: **done** (2026-12-08). 6 chapter scripts (ch04, ch05, ch06, ch08, ch12, ch13) and their
do-files, 47 results: 43 ✅, 0 ⚠️, 4 ❌ (`ex8_5_*`: `sp.weighted_rank(conditional=True)` scores
tied extremes as the author's `gwgtRankC` does, not as `wgtRankC`, the function of the book's
example), no 🎲. See [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md).
Deviations from the plan below:

- The Stata reference for the sensitivity analyses is a Mata port of the author's R functions
  ([`stata/itos_setup.do`](stata/itos_setup.do)), checked against R's output, so the Γ > 1
  examples planned as ⛔ are compared (✅).
- Example ids are numeric (`ex6_1_desc`, not `exB_medians`; no `chNN_tighten_blocks`): the
  balance check is in `ch06`, `noether` and the `gwgtRankC` example in `ch08`, `tighten` in
  `ch12`. The help pages do not place them in the book; the numbers are this port's choice.
- Section 4.3's match is not unique and R truncates matching costs to integers
  (`rcbalance::callrelax`): Table 4.3 is computed on StatsPAI's match; the B–N half of
  `bingeM` is rebuilt and printed (⛔), the B–P half is not.
- `tighten` is run and printed (⛔); its counts are set against R's in the script.
- Not covered: informedSen, `MASS::huber`, the `PeriND` example and the `nbpMatching`
  rebuilds, `stepSolve`, boxplots. The conditional test with two treated per block and
  `wgtRankCI` are printed (they equal R), not compared.
- R references for the notes were computed with the sources in `original/`; `rcbalance`
  was installed into the user R library for `makematch`/`tighten`.

## Scope

- Book's code, in `original/`:
  - `iTOS/` (1.0.3): `R/*.R` (16 functions: matching helpers `startcost`,
    `addMahal`, `addcaliper`, `addNearExact`, `addinteger`, `addquantile`,
    `makenetwork`, `makematch`; balance `evalBal`; sensitivity helpers
    `noether`, `amplify`, `ev`, `evall`, `computep`, `zeta`, `gconv`) and
    `man/*.Rd` (20 help pages).
  - `weightedRank/` (0.7.2): `wgtRank`, `wgtRankC`, `gwgtRank`, `gwgtRankC`,
    `wgtRankCI`, `wgtRanktt`, `dwgtRank`, `ef2C`, `amplify`, `stepSolve`.
  - `tightenBlock/` (0.1.8): `tighten` and its matching helpers.
  The help pages say which book section/table an example reproduces only in
  a few places (Section 4.3 / Table 4.3, Section 5.4, Table 8.1, Chapter 12,
  Tables 13.2–13.3); the rest must be placed by reading the book.
- Data module: `itos_data.py` — `read(name)`, `names()`; 8 data sets
  (`aHDL`, `binge`, `bingeM` from iTOS; `aBP`, `aHDLe`, `Peri24and15`,
  `PeriND` from weightedRank; `aHDLt` from tightenBlock).
- Planned scripts: 7 chapter scripts, about 60 examples. Stata can check
  about 20 (propensity-score logits, t-tests and rank tests of balance,
  Wilcoxon/Quade statistics at Γ=1 written in Mata, amplification, the
  truncated product). Weighted-rank sensitivity bounds, evidence-factor
  analyses and the two-criteria match have no Stata command: they are
  checked against closed forms where one exists and otherwise against the
  values the R examples print (kept in comments; "not compared").
- Out of scope: boxplots; the `\donttest` blocks that rebuild `Peri24and15`
  and `PeriND` from the `aamatch::PeriMatched` data by optimal
  non-bipartite matching (`nbpMatching`), which is neither in StatsPAI nor
  in Stata and whose input data set is not downloaded; `stepSolve` (a
  bisection utility).

## Chapter plan

Chapter numbers come from the help pages where they are cited; confirm the
others in the book's contents before naming files.

### ch04_binge_propensity_match.py — Section 4.3, an elementary match (Table 4.3)
Original code: `original/iTOS/man/binge.Rd` (examples from line 57; the
function `matchPropensity` and the Table 4.3 block at its end).
Data: `read("binge")` — 4,627 rows; `AlcGroup` ∈ {B, N, P}; B (206) vs N.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_3_counts | `table(AlcGroup)`, `table(AlcGroup, ageC)`, `table(AlcGroup, smokenowf)` | binge.Rd, first block | pandas crosstab | `tab AlcGroup ageC` | ✅ (cells as scalars) |
| ex4_3_ps | Propensity score `glm(z ~ age+female+education+smokenow+smokeQuit+bpRX+bmi+vigor+waisthip, binomial)` on B vs N | binge.Rd `matchPropensity` | `sp.logit("z ~ age + female + education + smokenow + smokeQuit + bpRX + bmi + vigor + waisthip", data=dt)` | `logit z age female education smokenow smokeQuit bpRX bmi vigor waisthip` | ✅ |
| ex4_3_match | Caliper (0.2 sd of p, penalty 10, doubled at 0.4) on the left + integer fine balance on `(p>.05)+(p>.1)+(p>.15)+(p>.2)` on the right; `makematch(ncontrols=1)` | binge.Rd | `sp.two_criteria_match(dt, "z", pair=..., balance=..., ps=...)` — check that its left/right costs can be given as matrices; compare the **total cost** and, if the optimum is unique, the matched SEQNs | none | ⛔ (total cost vs R value in a comment) |
| ex4_3_tab | Table 4.3: two-sample t-test p-values of 10 covariates in the matched sample | binge.Rd tail | `sp.ttest(m, y=v, by="z", paired=False)` (Welch: `unequal=True`, as R's default `t.test`) | `ttest v, by(z) unequal` → `r(p)` | ✅ **only if** the matched sample is the same; otherwise run it on the matched sample saved by the R example (`bingeM` is the published matched sample for the 3-group design, not this 2-group match) |

Because `ex4_3_tab` depends on the match, plan it as: build the match in
StatsPAI; if the matched sets differ from R's, say so and compute Table 4.3
on StatsPAI's match in both StatsPAI and Stata (Stata reads the matched
sample from a CSV written by the script — data drawn/constructed in Python,
read by Stata, is the repository's usual pattern).

### ch05_two_criteria_matching.py — Chapter 5, distance matrices and two-criteria matching (Section 5.4)
Original code: `original/iTOS/man/startcost.Rd`, `addMahal.Rd`,
`addcaliper.Rd`, `addNearExact.Rd`, `addinteger.Rd`, `addquantile.Rd`,
`makenetwork.Rd`, `makematch.Rd` (examples; the B–N and B–P matches of
`bingeM`), and the matching `R/*.R` files.
Data: `read("binge")` (five rows: SEQN 109315, 109365, 109266, 109273,
109290 [and 109332 for `addinteger`]).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_startcost | 2×3 zero cost matrix | startcost.Rd | NumPy | — | trivial, no parity row |
| ex5_addmahal | Rank-based Mahalanobis distance on (age, female) for the 5 people | addMahal.Rd, addMahal.R | no exported StatsPAI function → NumPy port of `addMahal.R` | Mata port of the same formula | ✅ (6 cells) |
| ex5_nearexact | Near-exact penalties on female; age<40 (10); age<60 (5) | addNearExact.Rd | NumPy | Mata | ✅ |
| ex5_caliper | Age caliper 10, `twostep` TRUE/FALSE, asymmetric c(−2, 10) | addcaliper.Rd | NumPy | Mata | ✅ |
| ex5_integer | `addinteger(dist, z, education, penalty=3)` | addinteger.Rd | NumPy | Mata | ✅ |
| ex5_quantile | `addquantile(..., pct=c(1/4,1/2,3/4), penalty=5)[1:5,1:7]` (B vs N) | addquantile.Rd | NumPy | Mata (`_pctile`, check R `quantile` type 7 vs Stata definition) | ⚠️ quantile definitions differ; use R type 7 in both |
| ex5_network | `makenetwork(Ldist, Rdist)` edge list | makenetwork.Rd | `sp.two_criteria_match` internals | — | ⛔ |
| ex5_bingeM | The B–N and B–P matches with control costs that produced `bingeM` | makematch.Rd (`\donttest`) | `sp.two_criteria_match` | — | ⛔; compare balance of StatsPAI's match with `read("bingeM")` |

### ch06_balance.py — evaluating covariate balance (evalBal)
Original code: `original/iTOS/man/evalBal.Rd`, `original/iTOS/R/evalBal.R`.
Data: `read("bingeM")` — 618 rows = 206 × (B, N, P); covariates `age`,
`female`, `education`, `bmi`, `waisthip`, `vigor`, `smokenow`, `bpRX`,
`smokeQuit`.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| exB_medians | `tapply(age/bmi, AlcGroup, median)`, means of education, female, smokenow, vigor, smokeQuit | bingeM.Rd | pandas groupby | `tabstat ..., by(AlcGroup) stat(median mean)` | ✅ |
| exB_actual | Balance p-values of the 9 covariates, B vs P: Wilcoxon rank-sum for continuous, χ² for binary (`balBP$actual`) | evalBal.Rd | `sp.ranksum(d, v, "z")`, χ² via `pd.crosstab` + `scipy.stats.chi2_contingency(correction=False)`; check what `evalBal.R` does with `nunique` | `ranksum v, by(z)` (export `r(z)`, `r(p)`); `tab v z, chi2` (`r(p)`) | ✅ |
| exB_truncprod | Truncated product of the 9 p-values (`trunc=0.2`, and `trunc=1` for B vs all) | evalBal.R | `sp.truncated_product(p, trunc=0.2)` | Mata closed form (Zaykin et al. 2002) | ✅ |
| exB_sim | 100 simulated randomized experiments (`set.seed(5)`, `reps=100`): `simBetter` counts | evalBal.Rd | NumPy permutations of z within matched sets | Stata reads the same permutations from CSV | ✅ if the permutations are drawn once in Python and read by Stata; otherwise 🎲 |

Chapter number: confirm in the book (balance is discussed with the matching
chapters).

### ch08_weighted_rank.py — Table 8.1 and the weighted rank statistics
Original code: `original/iTOS/man/aHDL.Rd` (Table 8.1 block),
`original/weightedRank/man/wgtRank.Rd`, `gwgtRank.Rd`, `wgtRankCI.Rd`,
`wgtRanktt.Rd`, `wgtRankC.Rd`, `original/weightedRank/R/*.R`.
Data: `read("aHDL")` — 1,624 rows = 406 blocks × 4 (`hdl`; the treated
individual is first in each block); `read("aHDLe")` — 2,888 rows = 722
blocks × 4.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_wilc, quade, u868, u878 | `wgtRank(y, gamma=5, phi=...)` for the four weightings (Table 8.1) | aHDL.Rd lines 78–83 | `sp.weighted_rank(y, treated=1, gamma=5, phi="wilcoxon"/"quade"/"u868"/"u878")` with `y = hdl.reshape(406, 4)` | none for Γ>1 | ⛔ (R values in comments) |
| ex8_1_g1 | Same four statistics at Γ=1 (randomization tests) | wgtRank.R | `sp.weighted_rank(..., gamma=1)` | Mata: within-block ranks, block weights from ranked ranges, expectation/variance under randomization | ✅ (closed form) |
| ex8_wgtrank_gammas | `wgtRank` at Γ = 3.5, 4.5, 4.6, 5.4, 6 | wgtRank.Rd | `sp.weighted_rank` | — | ⛔ |
| ex8_amplify | `amplify(3.5, 8)`, `(4.6, 8)`, `(5.4, 8)`, `(6, 8)`, `amplify(4, 5:19)` | wgtRank.Rd, iTOS amplify.Rd | `sp.amplify` | Mata (ΓΛ−1)/(Λ−Γ) | ✅ |
| ex8_brown | `phifunc=brown` (custom block weights) | wgtRank.Rd | `sp.weighted_rank(phi=callable)` | — | ⛔ |
| ex8_ci | `wgtRankCI` at Γ=1 and 3.7 | wgtRankCI.Rd (`\donttest`) | `sp.weighted_rank(..., estimates=True)` | — | ⛔ |
| ex8_tt | `wgtRanktt(phi1, phi2, gamma)` (test twice) | wgtRanktt.Rd | `sp.weighted_rank(phi=["wilcoxon","quade"], gamma=4.4)` (adaptive) | — | ⛔ |
| ex8_conditional | `wgtRankC` on aHDLe, Γ = 6.65, 6.24, 5.28, 4.9 | wgtRankC.Rd | `sp.weighted_rank(..., conditional=True)` | — | ⛔ |
| ex8_noether | `noether(y, f=0 / 2/3, gamma=3)` on simulated N(0.5,1), n=1000, `set.seed(1)` | noether.Rd | `sp.noether_test(y, f=..., gamma=3)` with y drawn in Python, written to CSV | Mata: sign test on the top fraction, binomial bound at Γ | ✅ (same y read by Stata) |

### ch12_negative_control.py — Chapter 12, unaffected outcomes (mercury)
Original code: `original/iTOS/man/aHDL.Rd` (last lines),
`original/weightedRank/man/aHDLe.Rd`.
Data: `read("aHDL")` (`mmercury`, about half missing).

The help page only tabulates `is.na(mmercury)` by group and points to the
`informedSen` package, which is not in `original/`. Plan: the table (✅
`tab`), and leave the informed sensitivity analysis as a gap unless the
porter adds `informedSen` to `tools/fetch_original.py`.

### ch13_evidence_factors.py — Tables 13.2 and 13.3, two control groups
Original code: `original/iTOS/man/bingeM.Rd` (last lines),
`original/weightedRank/man/ef2C.Rd`, `dwgtRank.Rd`, `aBP.Rd`.
Data: `read("bingeM")` (206 blocks × (B, N, P), `bpCombined`);
`read("aBP")` (207 blocks × 3; diastolic and systolic).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_wgtrank | `wgtRank(y, gamma=2)` on bpCombined | bingeM.Rd | `sp.weighted_rank(y, treated=1, gamma=2)` | — | ⛔ |
| ex13_2_ef | `ef2C(y, gamma=2, upsilon=2, m1=c(6,6), range=TRUE, scores=1:3)` (Table 13.2) | bingeM.Rd | `sp.evidence_factors(y, gamma=2, upsilon=2, phi=..., scores=(1,2,3), block_scale="range")` — map `m1=c(6,6)` to `phi` per the docstring | — | ⛔ |
| ex13_3_ef | `ef2C(..., upsilon=2.3, m1=c(6,8), range=FALSE, scores=c(1,2,5))` (Table 13.3) | bingeM.Rd | `sp.evidence_factors(..., scores=(1,2,5), block_scale="gap")` | — | ⛔ |
| ex13_aBP_ef | `ef2C` and `dwgtRank` on the combined aBP outcome, Γ=2.3/2.6, Υ=1.45/1.7 | ef2C.Rd, dwgtRank.Rd | `sp.evidence_factors`, `sp.weighted_rank` | — | ⛔ |
| ex13_aBP_wilcox_ci | `wilcox.test(..., conf.int=TRUE)` CIs of the three pairwise differences (Figure 2 of Rosenbaum 2023) | aBP.Rd | `sp.rosenbaum_bounds(d, zeros, gamma_grid=[1], estimates=True)` | `signrank`; HL interval via `rbounds d, gamma(1)` (SSC, installed) | ✅ |
| ex13_truncprod | Combining the two factors' p-values | ef2C.R | `sp.truncated_product` | Mata | ✅ |

### chNN_tighten_blocks.py — tightening matched blocks (tightenBlock)
The help page does not cite a chapter; read it from the book.
Original code: `original/tightenBlock/man/tighten.Rd`, `original/tightenBlock/R/tighten.R`.
Data: `read("aHDLt")` — 1,624 rows.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| exT_tighten | Keep 2 of 3 controls per block, balancing `ibmi` and BMI categories | tighten.Rd | `sp.matching.tighten_blocks(d, "z", "block", covariates=["age","education"], fine_balance=[...], ratio=2)` | — | ⛔; compare counts (`table(result$z)`) and kept SEQNs against R |
| exT_huber | Huber M-estimates of HDL by group (`MASS::huber`) | aHDLt.Rd | no StatsPAI Huber location estimate exported (check `sp.search_functions("huber")`) | `rreg` is a regression M-estimator with a different tuning; not comparable | ⛔ |

## Book-specific pitfalls

- **Block layout.** The examples reshape long data with
  `t(matrix(x, J, I))`: rows of the long data are block-major, treated first.
  In NumPy: `x.to_numpy().reshape(I, J)`. Never sort the data first.
- **Column order matters.** `dwgtRank(y[,3:1], ...)` reverses the columns;
  `wgtRankC` reorders `y[,c(1,3,2,4)]`. Copy the reordering exactly.
- **phi spellings.** R uses `"wilc"`; `sp.weighted_rank` uses `"wilcoxon"`.
  `m1=c(6,8)` in `ef2C` is a pair of U-weights (one per factor).
- **Two-sided tests.** weightedRank functions are one-sided; R examples get
  the other side by passing `-y`.
- **Quantiles.** `addquantile` uses R's `quantile()` (type 7); NumPy's
  default `np.quantile` is type 7, Stata's `_pctile` is not.
- **Matching solvers.** `makematch` uses `rlemon` (min-cost flow). Ties in
  cost make several optimal matches; compare total cost first, matched sets
  only when the optimum is unique.
- **Randomness.** `evalBal` (`set.seed(5)`) and `noether` (`set.seed(1)`)
  use R's RNG; draws in Python will differ. Draw once in Python with a fixed
  seed, write a CSV, read it in Stata.
- **StatsPAI lineage.** `sp.weighted_rank`, `sp.evidence_factors`,
  `sp.noether_test`, `sp.amplify` and `sp.truncated_product` cite the same
  papers as weightedRank/iTOS; their docstrings say how options map. Read
  them before assuming an option is missing.

## StatsPAI gaps found while planning

- Exported distance-matrix builders for matching: `startcost`, rank-based
  `addMahal`, `addcaliper` (with `twostep` and asymmetric calipers),
  `addNearExact`, `addinteger`, `addquantile` (needed to reproduce the
  book's matches term by term).
- `evalBal`: balance tests with simulated randomized experiments and the
  truncated product of covariate p-values.
- Huber M-estimate of location (`MASS::huber`).
- Informed sensitivity analysis (`informedSen`), used for Chapter 12.
- Verify, while porting, whether `sp.two_criteria_match` accepts arbitrary
  left/right cost matrices and `controlcosts`; if not, the book's matches
  cannot be reproduced.

## Suggested order

1. ch08_weighted_rank (M): the core statistics; the Γ=1 Mata reference.
2. ch13_evidence_factors (M).
3. ch06_balance (S).
4. ch05_two_criteria_matching (M): distance helpers in NumPy and Mata.
5. ch04_binge_propensity_match (M): depends on ch05's helpers.
6. ch12_negative_control (S), chNN_tighten_blocks (S).
