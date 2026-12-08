# Porting plan: Rosenbaum, *Design of Observational Studies* (2nd ed., 2020)

Status: **done** (2026-12-08, StatsPAI 1.47.0): 8 chapter scripts (Ch. 2, 3, 5, 9/11, 14, 17/19.2, 19.2, 20), 52 compared, 52 ✅; see [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md). Example ids and script names differ from the plan below where the book's numbering required it (`ex3_43_lead`, `ex19_2_*`, `ex20_1_*`/`ex20_2_*`, `ch19_ustat_mstat.py`, `ch20_evidence_factors.py`). The book's computations are matched-pair and matched-set
randomization tests and their sensitivity analyses (Γ bounds), plus the
distance matrices used to build matches; the port re-runs the `\examples`
sections of the DOS2 help pages, which reproduce the book's tables.

## Scope

- Book's code: the author's R package DOS2 0.5.2, in `original/`:
  `original/R/*.R` (12 functions) and `original/man/*.Rd` (26 help pages).
  The book's analyses are the `\examples` sections of the help pages; the
  help pages name the book table they reproduce. The examples also call
  three other packages of the author (`sensitivitymult`, `sensitivitymv`,
  `senstrat`) and `optmatch::pairmatch` / `fullmatch` (inside `\dontrun`).
- Data module: `dos_data.py` — `read(name)`, `names()`; 14 data sets
  (`NSW`, `angristlavy`, `antineoplastic`, `costa`, `dynarski`, `frontseat`,
  `hcyst`, `lead`, `periodontal`, `pinto`, `schoket`, `tannery`, `teeth`,
  `werfel`). R factors come back as pandas categoricals.
- Planned scripts: 9 chapter scripts, about 75 examples. Stata can check
  about 30 of them (signed-rank and rank-sum tests, Hodges–Lehmann
  estimates, the Wilcoxon sensitivity bounds through the SSC command
  `rbounds`, logit propensity scores, Mahalanobis distance matrices computed
  in Mata). The rest (U-statistic and M-statistic sensitivity analyses,
  coherence, cross-cut tests, evidence factors, amplification) have no Stata
  command: they are checked against closed forms and the book's printed
  numbers (see "What ⛔ examples are checked against").
- Out of scope: the boxplots and quantile plots (`angristlavy`, `costa`,
  `pinto`, `schoket`, `periodontal`, `crosscutplot`), and the optimal
  matches themselves (`optmatch::pairmatch` / `fullmatch`, all inside
  `\dontrun`): neither StatsPAI nor Stata reproduces optmatch's network-flow
  solution set-for-set (see pitfalls). The distance matrices that feed the
  match *are* in scope.

### What ⛔ examples are checked against

The repository's rule is Stata parity. For Rosenbaum's own statistics there
is no Stata command, so:

1. When the statistic has a closed form (Wilcoxon signed-rank bound at Γ,
   sign test bound, amplification `amplify(Γ, Λ)`), write the closed form in
   the do-file in Mata and export it with `psc` — that *is* a Stata
   reference run, and the example is ✅ checkable.
2. Otherwise, record the R value printed in the help page / book in a
   comment next to the StatsPAI call and in `PARITY_NOTES`, and mark the
   example "not compared" in the chapter's markdown. Do not invent a Stata
   reference.

## Chapter plan

Book chapter numbers follow the 2nd edition. The help pages cite them
("Table 9.5", "Section 3.5", ...).

### ch02_nsw_experiment.py — Ch. 2, Causal inference in randomized experiments
Original code: `original/man/NSW.Rd` (examples, lines 36–46).
Data: `read("NSW")` — 370 rows = 185 matched pairs (`z`, `re78`, `id`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_2_tab | Table 2.2: the five pairs with ids 15, 37, 46, 151, 181 | NSW.Rd:39–41 | pandas filter | `list if inlist(id,15,37,46,151,181)` | ✅ (scalars: re78 of the 10 rows) |
| ex2_fn7_signrank | Wilcoxon signed-rank test of the 185 pair differences | NSW.Rd:43–45 | `sp.signrank(df, "dif")` | `signrank dif = 0` (export `r(z)`, `r(p)`) | ✅ |
| ex2_fn7_hl | Hodges–Lehmann estimate and 95% CI of the effect | NSW.Rd:45 (`conf.int=TRUE`) | `sp.rosenbaum_bounds(dif, zeros, gamma_grid=[1], estimates=True)` → `hl_lower`, `ci_lower`, `ci_upper` at Γ=1 | `rbounds dif, gamma(1)` prints HL and CI; or Walsh averages in Mata | ✅ |

Note: R's `wilcox.test` uses the exact distribution for n < 50 without ties;
n = 185 here, so normal approximation with continuity correction — Stata's
`signrank` has no continuity correction. Export the statistic, not R's p.

### ch03_sensitivity_pairs.py — Ch. 3, Two simple models / sensitivity analysis for matched pairs
Original code: `original/man/senWilcox.Rd` (examples), `original/man/senWilcoxExact.Rd`,
`original/R/senWilcox.R`, `original/R/senWilcoxExact.R`. (The exact
convolution helper `gconv` is in the iTOS package, see
`../rosenbaum-observational-studies-theory/original/iTOS/R/gconv.R`.)
Data: `read("werfel")` (39 pairs, `d = serpc_p - cerpc_p`), `read("lead")` (33 pairs, `dif`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_5_senwilcox | Approximate one-sided p-value bound at Γ=3 (Section 3.5) | senWilcox.Rd ex. line 2 | `sp.rosenbaum_bounds(d, zeros, gamma_grid=[3], method="wilcoxon")` | `rbounds d, gamma(3)` → sig+ | ✅ |
| ex3_6_amplify | Amplification of Γ=3 at Λ = 5, 5.8, 7 (Section 3.6) | senWilcox.Rd (`sensitivitymult::amplify(3, c(5,5.8,7))`) | `sp.amplify(3, [5, 5.8, 7])` | Mata closed form Δ = (ΓΛ−1)/(Λ−Γ) | ✅ |
| ex3_t43_lead_g1, ex3_t43_lead_g2 | Two-sided CI for the effect at Γ=1, 2 (Rosenbaum 2002, Tables 4.3–4.4) | senWilcox.Rd (`conf.int=TRUE, alternative="twosided"`) | `sp.rosenbaum_bounds(dif, zeros, gamma_grid=[1,2], alternative="two-sided", estimates=True)` | `rbounds dif, gamma(1 2)` (HL bounds, CI) | ✅ |
| ex3_g1_check | At Γ=1 senWilcox equals `wilcox.test(exact=FALSE, correct=FALSE)` | senWilcox.Rd last 2 lines | `sp.signrank` | `signrank` | ✅ |
| ex3_9_exact | Exact one-sided p-value bound at Γ=2 (Section 3.9) | senWilcoxExact.Rd | no StatsPAI exact version (only the normal approximation) | no Stata command | ⛔ gap; put the value R prints (run the help-page example once in local R) in a comment |
| ex3_t33_ci | One-sided CI at Γ=3 by inverting the exact test at shifts 0.0935 / 0.0936 (Table 3.3) | senWilcoxExact.Rd | gap (exact) | — | ⛔ |

### ch05_coherence.py — Ch. 5, Opportunities, devices and instruments (coherence, Table 5.3; Table 5.5)
Original code: `original/man/cohere.Rd`, `original/man/planScheffe.Rd`,
`original/man/pinto.Rd`, `original/R/cohere.R`, `original/R/planScheffe.R`.
Data: `read("angristlavy")` (86 pairs, `avgmath`, `avgverb`, `z`, `pair`),
`read("teeth")` (`either4up`, `either4low`, `smoker`, `mset`),
`read("pinto")` (22 pairs, `mn`, `group`, `longEx`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_3_cohere_w11 … w01 | Coherent signed-rank test of two outcomes, weights (1,1), (1,0), (0,1); Γ=1 and 1.65 (Table 5.3) | cohere.Rd 1st block | no StatsPAI function (`cohere`) | — | ⛔ gap |
| ex5_3_cohere_w10_as_wilcox | With weight (1,0) cohere = signed-rank of math only | cohere.Rd | `sp.rosenbaum_bounds(..., gamma_grid=[1,1.65])` | `rbounds` | ✅ |
| ex5_scheffe | `planScheffe(2)`: critical values 1.895 and 7.077 | planScheffe.Rd | none (one line: `scipy.stats.chi2.ppf`) | `invchi2tail(2, .05)` etc. | ✅ (scalars) |
| ex5_5_pinto_g1, g2, g33, long_g33 | senWilcox of the 22 painter pairs at Γ=1, 2, 3.3, and of the 12 long-exposure pairs at Γ=3.3 (Table 5.5) | pinto.Rd | `sp.rosenbaum_bounds` | `rbounds d, gamma(1 2 3.3)` | ✅ |

### ch09_distance.py — Ch. 9, Basic tools of multivariate matching (Tables 9.5, 9.6)
Original code: `original/man/mahal.Rd`, `original/man/smahal.Rd`,
`original/man/addcaliper.Rd`, `original/man/addalmostexact.Rd`,
`original/R/mahal.R`, `original/R/smahal.R`, `original/R/addcaliper.R`,
`original/R/addalmostexact.R`.
Data: `read("costa")` — 47 rows (21 welders, 26 controls); `z = welder=="Y"`,
`x = (age, race=="A", smoker=="Y")`.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_5_ps | Propensity score `glm(z ~ age+aa+smoker, binomial)` | mahal.Rd | `sp.logit("z ~ age + aa + smoker", data=d)` | `logit z age aa smoker` | ✅ |
| ex9_5_mahal | Mahalanobis distance matrix, first 6 columns (Table 9.5) | mahal.Rd, mahal.R | no exported StatsPAI function for the treated×control matrix (`sp.match` builds one internally) → compute in the script with NumPy, documented | Mata: `invsym(variance(X))`, loop | ✅ (export the 21×6 block as scalars `ex9_5_mahal_r1c1` … or one `pex`-style Fit) |
| ex9_6_smahal | Rank-based (robust) Mahalanobis distance (Table 9.6) | smahal.R | gap (no exported robust Mahalanobis) → NumPy in script | Mata: ranks with average ties, scaled covariance as in `smahal.R` | ✅ |
| ex9_5_caliper | Penalty for |ps diff| > 0.5 sd (`addcaliper`) | addcaliper.R | NumPy | Mata | ✅ |
| ex11_1_fine | `fine()` expands dmat for fine balance on `aa` (Table 11.1) | fine.Rd, fine.R | NumPy | Mata | ✅ |
| ex9_almostexact | `addalmostexact(dmat, z, smoker, mult=10)` | addalmostexact.Rd | NumPy | Mata | ✅ |

The optimal pair match (`optmatch::pairmatch`) is out of scope; if the
porter wants it, `sp.optimal_match(..., metric="mahalanobis", caliper=...)`
(Hungarian algorithm) can be compared on the *total distance* only, and only
when the solution is unique.

### ch14_dynarski.py — Ch. 14, A matched observational study (Tables 14.1–14.5)
Original code: `original/man/dynarski.Rd` (examples, about 90 lines; the
match is inside `\dontrun`).
Data: `read("dynarski")` — 2,820 rows; `zb`, covariates in columns 3–10.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_2_tab | Table 14.2: counts of `zb` | dynarski.Rd | `value_counts` | `tab zb` | ✅ |
| ex14_3_ps | Propensity score logit on 8 covariates | dynarski.Rd | `sp.logit` | `logit zb faminc incmiss black hisp afqtpct edmissm edm female` | ✅ |
| ex14_3_smahal | Robust Mahalanobis distances, first 5×5 (Table 14.3) | dynarski.Rd + smahal.R | NumPy (same helper as ch09) | Mata | ✅ |
| ex14_4_caliper | Caliper 0.2 penalty, first 5×5 (Table 14.4) | addcaliper.R | NumPy | Mata | ✅ |
| ex14_5_match | 1-to-10 optimal full match, 131 sets (Table 14.5) | `\dontrun` | `sp.full_match` is propensity-based, not the same network | — | ⛔ out of scope (document) |

### ch17_schoket.py — Ch. 17 (schoket.Rd: "Compare with Chapter 17"); U-statistics of Section 19.2
Original code: `original/man/schoket.Rd`, `original/man/senU.Rd`,
`original/man/lead.Rd`, `original/R/senU.R`.
Data: `read("schoket")` (25 pairs, `d = adductsw - adductsc`), `read("lead")`.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex17_senwilcox_g1, g15 | senWilcox at Γ=1, 1.5 | schoket.Rd | `sp.rosenbaum_bounds` | `rbounds d, gamma(1 1.5)` | ✅ |
| ex17_signtest | `senU(m=1,m1=1,m2=1)` = sign test; equals `prop.test(..., correct=FALSE)` | senU.Rd | `sp.rosenbaum_bounds(..., method="sign")` | `signtest d = 0`; Mata binomial bound at Γ | ✅ |
| ex17_senU_m2, m5 (Γ=1, 1.5, 1.8, 2) | U-statistic tests (m,m1,m2)=(2,2,2), (5,5,5) | senU.Rd | `sp.weighted_rank(y, treated=1, gamma=..., phi=(m,m1,m2))` on the n×2 array (treated, control) — check that pairs (J=2) with U-weights reproduce `senU`; if not, gap | no Stata command | ⛔ (R values from the help page) |
| ex19_2_senU_455 | (m,m1,m2)=(5,4,5) at Γ=1.8 (Section 19.2) | schoket.Rd | as above | — | ⛔ |
| ex_lead_t2 | `senU(lead$dif, gamma=5.8, m=8,m1=5,m2=8)`, `gamma=5, (5,4,5)`, senWilcox Γ=5 (Rosenbaum 2011, Table 2) | lead.Rd, senU.Rd | `sp.weighted_rank` / `sp.rosenbaum_bounds` | `rbounds` for senWilcox only | senWilcox ✅, senU ⛔ |

### chNN_evidence_factors.py — the chapter "Evidence Factors" (tannery, antineoplastic)
The help page names the chapter but not its number: read it from the book's
contents and name the script accordingly.
Original code: `original/man/tannery.Rd` (stratified rank sums;
`sensitivitymult::separable1v`), `original/man/antineoplastic.Rd`
(`senstrat::hodgeslehmann`, `senstrat::senstrat`).
Data: `read("tannery")` (30 blocks of 3), `read("antineoplastic")` (59 rows).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex18_tannery_ranksum | Stratified rank sum of C in (E1,E2,C) = 35; deviate (35−60)/√20 | tannery.Rd | NumPy ranks within rows | Mata (`rowrank` loop) | ✅ |
| ex18_tannery_f1_g1, g6, g7 | Factor 1 sensitivity, `separable1v` at Γ=1, 6, 7 | tannery.Rd | `sp.rosenbaum_stratified(long, "y", "z", strata="block", score="stratum_rank", gamma=[1,6,7], bound="separable")` — check the `bound` option names in `help(sp.rosenbaum_stratified)` | none | ⛔ |
| ex18_tannery_ef | Combination of the two factors (truncated product) | tannery.Rd tail | `sp.truncated_product([p1, p2], trunc=0.2)` | Mata closed form (Zaykin et al. 2002) | ✅ for the combination given p1, p2 |
| ex18_antineo_senstrat | `senstrat(y, z1, str, gamma=20)` and factor 2 at Γ=2.75 | antineoplastic.Rd | `sp.rosenbaum_stratified(..., score="aligned_rank")` after the HL alignment | none | ⛔ |

### ch19_ustat_mstat.py — Section 19.2 and related: U- and M-statistics (hcyst, periodontal, frontseat)
The help pages cite Section 19.2 for the U-statistic; confirm that the
hcyst/periodontal/frontseat examples belong to the same chapter before
naming the script.
Original code: `original/man/hcyst.Rd`, `original/man/periodontal.Rd`,
`original/man/frontseat.Rd`, `original/man/crosscut.Rd`, `original/R/crosscut.R`.
Data: `read("hcyst")` (1,644 rows, 548 sets of 3), `read("periodontal")`
(882 rows, 441 pairs), `read("frontseat")` (17,014 rows).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex19_hcyst_senwilcox | senWilcox of log homocysteine pair diffs, Γ=1, 1.53 | hcyst.Rd | `sp.rosenbaum_bounds` | `rbounds` | ✅ |
| ex19_hcyst_senU | senU (4,5,5), (7,8,8) at Γ=1.53, 1.7 | hcyst.Rd | `sp.weighted_rank` | — | ⛔ |
| ex19_hcyst_amplify | amplify(1.53, c(2,3)), (1.7, ...), (1.75, c(2,3,10)) | hcyst.Rd | `sp.amplify` | Mata closed form | ✅ |
| ex19_hcyst_crosscut | `crosscut(x, y)`, Γ=1.25 | crosscut.R | no StatsPAI function | — | ⛔ gap |
| ex19_hcyst_senm | `sensitivitymult::senm(..., gamma=1.75)` (Huber M-test; pairs vs triples; `inner=.5`) | hcyst.Rd | no StatsPAI function (M-statistics) | — | ⛔ gap |
| ex19_perio_* | senWilcox Γ=2.76 (✅ rbounds); senm (`inner`, `trim`) (⛔); crosscut (⛔); senU (⛔) | periodontal.Rd | as above | | mixed |
| ex19_frontseat_senmv | `senmv(-injurydif, gamma=5…11, trim=1, lambda=.99)` (Rosenbaum 2015, Tables 1–2) | frontseat.Rd | gap | — | ⛔ |

## Book-specific pitfalls

- **Zero differences.** `senWilcox` ranks zeros and gives them no weight
  (Pratt); `sp.rosenbaum_bounds(zero_method="pratt")` is the default and
  matches `rbounds`. `wilcox.test` drops zeros (Wilcoxon) — state which one a
  number follows.
- **rbounds output.** `rbounds` prints sig+ / sig−, t-hat+ / t-hat−, CI+ / CI−
  but stores little in `r()`. Before writing the do-files, check
  `return list` after `rbounds`; if the numbers are not stored, compute the
  Wilcoxon bound in Mata (expectation `Γ/(1+Γ)·Σ rank`, variance
  `Γ/(1+Γ)²·Σ rank²`) and say so in the do-file.
- **Sign conventions.** Several examples call the function on `-y` or swap
  treatment columns (`1-z` in `cohere`, `-injurydif` in `frontseat`); keep
  the same orientation.
- **One-sided vs two-sided.** DOS2 functions are one-sided ("greater") by
  default; `alternative="twosided"` doubles the smaller bound.
- **Factors.** `costa$welder`, `costa$race`, `costa$smoker` are factors with
  levels "Y"/"N", "A"/"C"; build 0/1 indicators exactly as the help page does.
- **Distance matrices.** `mahal.R` uses `cov()` of the pooled sample (n−1
  denominator); `smahal.R` replaces each covariate by its ranks (average
  ties) and rescales the diagonal so tied covariates are not over-weighted —
  copy the algorithm from `original/R/smahal.R` line by line into NumPy and
  Mata.
- **`hcyst` pairs.** The paired analysis drops the second control:
  `ind <- rep(1:3, 548)`, keep `ind != 3`. The row order of `read("hcyst")`
  must be R's order (it is; do not sort).
- **Packages not in DOS2.** `sensitivitymult`, `sensitivitymv`, `senstrat`
  are separate CRAN packages; their code is not in `original/`. If the
  porter needs their algorithms, add them to `tools/fetch_original.py` for
  this book (GitHub mirror `cran/<pkg>` at a tag) rather than guessing.

## StatsPAI gaps found while planning

- Exact (non-asymptotic) Wilcoxon sensitivity p-value and CI (`senWilcoxExact`).
- Coherent multi-outcome signed-rank test with Scheffé correction (`cohere`, `planScheffe`).
- Cross-cut test for dose–response (`crosscut`).
- Huber M-statistic sensitivity analysis for matched sets (`sensitivitymult::senm`, `sensitivitymv::senmv`, `inner`/`trim`).
- Exported treated×control distance builders: Mahalanobis, rank-based Mahalanobis, caliper/almost-exact penalties, fine-balance expansion (`mahal`, `smahal`, `addcaliper`, `addalmostexact`, `fine`).
- Confirm that `sp.weighted_rank` with `phi=(m, m1, m2)` on pairs reproduces `senU`; if not, `senU` is a gap too.

## Suggested order

1. ch03_sensitivity_pairs (S) — establishes the `rbounds`/Mata Wilcoxon reference used everywhere.
2. ch02_nsw_experiment (S).
3. ch09_distance (M) — NumPy/Mata distance helpers, reused by ch14.
4. ch14_dynarski (M).
5. ch05_coherence (S; mostly ⛔ besides Table 5.5).
6. ch17_schoket (S), ch19_ustat_mstat (M), chNN_evidence_factors (M) — mostly ⛔; write them last, with the R numbers in comments and the gaps filed.
