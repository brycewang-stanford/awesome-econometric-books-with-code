# Porting plan: Hayashi, *Econometrics* (Princeton, 2000)

Status: done (2026-12-08): 108 ✅ · 0 ⚠️ · 2 ❌ over ch01–ch06, ch09, ch10;
see [`parity/PARITY.md`](parity/PARITY.md) and [`README.md`](README.md).
The chapter plans below were written before ch04–ch10 existed and are kept
for the record; where the port differs, it is because:

- ch04: the symmetry-restricted SUR (Table 4.4) *is* compared, through
  `sp.gmm` with the SUR weight and the restricted-OLS Σ̂ that Stata's
  `sureg, constraints()` uses (✅); the elasticities use the restricted γ;
  the exercise is the Griliches two-year system (the data set's
  `_80` variables): `sp.three_sls` against `reg3`, and two-step
  multiple-equation GMM through `sp.gmm` against Stata `gmm`. Iterated SUR
  is `sec4_7_isur`. The systemfit residual covariance divides by n − k
  (its default), not n.
- ch05: Hayashi's `FIXED.ASC` (rows of country, year, y_t, y_{t-1}) is
  laid out for fixed-effects estimation of y_t on y_{t-1}; the port does
  that (logs, annual) with pooled, FE, two-way FE, RE, FD, Hausman and the
  non-OPEC, non-communist subsample, rather than the 5-year MRW/Islam
  guess, which needs savings and population growth that `FIXED.ASC` lacks.
- ch06: the truncated-kernel (q = 4) standard errors are compared (✅),
  built from `sp.lrvar(kernel="truncated")` and checked against the same
  formula in Mata.
- ch09: no 1974–1990 subsample (17 observations).

## Scope

- **Book's code.** Hayashi published none. The `hayashir` package (Rachel
  Childers and colleagues) supplies it:
  - `original/vignettes/chapter-01.Rmd` … `chapter-08.Rmd`. Chapters 05, 07
    and 08 are stubs: "no empirical section in the text".
  - `original/R/*.R` holds the data documentation, with the sources and the
    chapter each set is used in.
  - `original/data-raw/*.R` holds the import scripts.
- **Data module.** `hy_data.py` reads the package's CSVs, pinned at commit
  753b146. The data sets:

  | Data set | Size | Used in |
  |---|---|---|
  | `nerlove` | 145 × 5 | Ch 1, Ch 2 exercise 2 |
  | `mishkin` | 491 × 7 | Ch 2 |
  | `griliches` | 758 × 20 | Ch 3 |
  | `greene` | 99 × 9 | Ch 4 |
  | `pwt` | 3,250 × 8 | Ch 5 exercise |
  | `yen`, `dm`, `pound` | 778 × 4 each | Ch 6 |
  | `lothiantaylor` | 200 × 4 | Ch 9 |
  | `moneydemand` | 90 × 4 | Ch 10 |

  `author_dir()` gives the folder of Hayashi's own files, if present.
- **Planned scripts.**
  - 8 in all: ch01–ch06, ch09 and ch10. ch01–ch03 exist.
  - About 45 new examples in ch04–ch10. About 35 can be checked against
    Stata (✅), 0 need Monte Carlo (🎲), and about 5 are not comparable (⛔).
- **Out of scope.**
  - Chapters 7 and 8 (extremum and ML theory): there is no data set, and
    the vignettes are empty.
  - Chapter 11 (not in the package).
  - Figures, except where a figure is the only output: then reproduce the
    data behind it.

### What is code-based and what is a guess

- **ch04 and ch06** follow the vignettes. Their table numbers are sure:
  Table 4.4, Table 4.5 and Table 6.2.
- **ch05, ch09 and ch10** have no vignette. They are planned from the data
  documentation ("Used in Chapter 9.6 and the Empirical Exercise of
  Chapter 9") and from the book's well-known applications:
  - Islam's (1995) panel growth regressions on the Penn World Table.
  - The Lothian–Taylor real exchange rate unit-root tests.
  - Stock–Watson's DOLS estimate of money demand.

  The exact specifications and exercise parts are marked *(guess)*. Read
  them off the book before naming an id.
- **Ids** follow the existing scripts:
  - `secN_M_<name>` for the text's application section.
  - `exN_<k><part>_<name>` for empirical exercise *k*, part *part*, as in
    `ex1_1e_g1`.

## Chapter plan

### ch01_finite_sample.py, ch02_large_sample.py, ch03_single_gmm.py — done
These scripts exist; their ids run `sec1_7_*`, `ex1_1*`, `sec2_11_*`,
`ex2_1_*`, `ex2_2_*`, `sec3_9_*` and `ex3_1_*`. Do not redo them.

There is one caution for ch03. The vignette's IV equation
(`chapter-03.Rmd:56-80`) may not be the book's Table 3.2 specification: its
regressor list differs from the text. The existing script follows the
text. Keep it that way.

### ch04_multiple_equation_gmm.py — Multiple-Equation GMM
Original code: `original/vignettes/chapter-04.Rmd:1-148`.

Data: `read("greene")`. This is the 1970 cross-section of 99 firms. The cost
shares (`labor_share`, `capital_share`, `fuel_share`) sum to 1.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec4_7_summ | Table 4.3, summary statistics | chapter-04.Rmd:41-52 | `d.describe()` | `summarize` | ✅ |
| sec4_7_sur_u | Unrestricted SUR of the labour and capital share equations on ln(pL/pF), ln(pK/pF) and ln Q | chapter-04.Rmd:53-80 (without `restrict.matrix`) | `sp.sureg({"labor": ("labor_share", [...]), "capital": (...)}, d)` | `sureg (labor_share lpl lpk lq) (capital_share lpl lpk lq)` | ✅ |
| sec4_7_sur_sym | Table 4.4: the same SUR with the symmetry restriction γ12 = γ21 | chapter-04.Rmd:59-80 | no StatsPAI function (`sp.sureg` takes no constraints) | `constraint 1 [labor_share]lpk = [capital_share]lpl` then `sureg (…) (…), constraints(1)` | ⛔ → gap. Run the Stata side and keep its numbers in the notebook text. |
| sec4_7_gamma33 | γ33 and the other coefficients from adding-up, homogeneity and symmetry | chapter-04.Rmd:82-98 | arithmetic on the coefficients | `nlcom` after `sureg` | ⛔ (depends on the row above) |
| sec4_7_pooled_sigma | Equation-by-equation OLS of the three shares on ln prices and ln Q; residual covariance Σ | chapter-04.Rmd:100-123 | `sp.regress` × 3; `np.cov` of the residuals (divide by N, as systemfit does) | `regress` × 3, `correlate e1 e2 e3, covariance` (rescale by (N−1)/N) | ✅ |
| sec4_7_elast | Table 4.5: mean Allen–Uzawa substitution elasticities ηjk = (γjk + sj·sk)/(sj·sk) | chapter-04.Rmd:125-148 | arithmetic on `sec4_7_sur_u` or the Stata constrained γ | `nlcom` | ✅ with the unrestricted γ. The book's numbers use the restricted γ: note this. |
| ex4_1_* | Empirical exercise: the same system by multivariate regression/SUR, iterated to ML *(guess: parts a–d)* | — | `sp.sureg(..., method="igls")`. Check that the method value exists. | `sureg …, isure` | ✅ |

Effort: M.

### ch05_panel_data.py — Panel Data
Original code: none. The vignette is a stub (`chapter-05.Rmd`, "no
empirical section in the text").

Data: `read("pwt")`, with 125 countries over the 26 years 1965–1990. Islam
(1995) and Hayashi's exercise use 5-year averages or end points. Build the
5-year panel in the data step and check N against the book.

| Example id | What the book computes | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|
| ex5_1a_pooled | Growth regression: ln y(t) on ln y(t−5), ln s, ln(n+g+δ), pooled OLS *(guess)* | `sp.regress` | `regress` | ✅ |
| ex5_1b_fe | The same with country fixed effects (Islam's LSDV) *(guess)* | `sp.panel(d, f, entity="country_id", time="year", method="fe")` | `xtreg …, fe` | ✅ |
| ex5_1c_re | Random effects *(guess)* | `sp.panel(..., method="re")` | `xtreg …, re` | ✅ |
| ex5_1d_restricted | The MRW restriction (coefficients on ln s and ln(n+g+δ) equal and opposite) and the implied α *(guess)* | `sp.test`, `sp.nlcom` | `test`, `nlcom` | ✅ |
| ex5_1e_subsamples | Non-oil and non-communist samples (`opec_member`, `communist`) *(guess)* | subsets | `if` conditions | ✅ |

Effort: M. Most of the work is the data step, which is a guess until it is
checked against the book.

### ch06_serial_correlation.py — Serial Correlation
Original code: `original/vignettes/chapter-06.Rmd:1-116`.

Data: `read("yen")`, plus `dm` and `pound` for the exercise. Each has 778
weekly observations, January 1975 to November 1989, with the columns
`spot_rate`, `forward_30` and `spot_30` (logs).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec6_8_fe_acf | Figure 6.2: correlogram of s30 − f (the forecast error) | chapter-06.Rmd:56-64 | `sp.acf` | `corrgram e, lags(…)` | ✅ (values) |
| sec6_8_ols | Table 6.2: (s30 − s) on (f − s), OLS | chapter-06.Rmd:82-92 | `sp.regress("ds30 ~ fp", d)` | `regress ds30 fp` | ✅ |
| sec6_8_hac | Table 6.2 SEs with HAC, 4 lags, no prewhitening | chapter-06.Rmd:94-100 | `sp.regress(..., robust="hac", hac_lags=4)` (Bartlett) | `newey ds30 fp, lag(4)` | ✅ for Bartlett. The book's own SEs: see the pitfall on kernels. |
| sec6_8_wald | Wald test of β0 = 0, β1 = 1 with the HAC covariance | chapter-06.Rmd:102-107 | `sp.test(r, "Intercept = 0, fp = 1")` | `test (_cons = 0) (fp = 1)` | ✅ |
| ex6_1_dm / ex6_1_pound | The same regressions and Wald tests for DM/$ and £/$ *(guess: exercise parts)* | — | the same | the same | ✅ |
| ex6_1_truncated | SEs with the truncated (Hansen–Hodrick) kernel, q = 4 *(guess)* | — | no StatsPAI function: `sp.regress` has Bartlett (`hac`) and `ewc` only | `ivreg2 ds30 fp, robust kernel(truncated) bw(5)` (SSC, installed) | ⛔ → gap |

Effort: S.

### ch09_unit_roots.py — Unit-Root Econometrics
Original code: none (there is no Chapter 9 vignette).

Data: `read("lothiantaylor")`. This has 200 annual observations, 1791–1990,
with `usd_gbp`, `wpi_us` and `wpi_uk`. The real exchange rate is
z = ln(usd_gbp) + ln(wpi_uk) − ln(wpi_us). Check the sign convention in the
book.

| Example id | What the book computes | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|
| sec9_6_adf_c | ADF t-test of z with a constant; lag length p chosen as in the text (fixed p, and sequential t from p_max) *(guess: Section 9.6)* | `sp.unitroot(d, "z", test="adf", trend="c", lags=p)` | `dfuller z, lags(p) regress` | ✅ (fixed p on both sides) |
| sec9_6_adf_rho | ADF ρ-statistic (T·(ρ̂−1)/(1−Σζ̂)) | from the `regress` output of the ADF regression | `dfuller …, regress` + arithmetic | ✅ |
| sec9_6_adf_ct | The same with a trend | `trend="ct"` | `dfuller z, trend lags(p)` | ✅ |
| ex9_1_floating | Subsample 1974–1990 (recent float) vs the full sample *(guess)* | subsets | `if year >= 1974` | ✅ |
| ex9_1_dfgls / _pp | DF-GLS and Phillips–Perron *(guess)* | `sp.unitroot(test="dfgls"/"pp", lags=…)` | `dfgls z, maxlag(…)`, `pperron z, lags(…)` | ✅ (DF-GLS: compare at a fixed lag) |

Effort: S.

### ch10_cointegration.py — Cointegration
Original code: none.

Data: `read("moneydemand")`. This has 90 annual observations, 1900–1989,
with `log_m1`, `log_p`, `log_nnp` and `interest_rate`. Money demand is
m − p on y and R.

| Example id | What the book computes | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|
| sec10_5_ols | Static OLS of ln(M/P) on ln NNP and R | `sp.regress` | `regress` | ✅ |
| sec10_5_eg | Engle–Granger ADF test on the OLS residuals | `sp.engle_granger(d, ["mp","y","R"], lags=p)` | `regress`, `predict u, r`, `dfuller u, noconstant lags(p)` | ✅ (the statistic; critical values come from different tables) |
| sec10_5_dols | Stock–Watson DOLS: levels plus leads and lags of Δy and ΔR, Newey–West SEs *(guess: the book's lead/lag length)* | no StatsPAI function (no DOLS). It can be built from `sp.regress` with the leads and lags as regressors plus `robust="newey"`, but that is hand-rolled: report as a gap. | `regress mp y R L(-p/p).dy L(-p/p).dR` then `newey …, lag(q)`; `cointreg` (SSC) is **not** installed | ✅ for the hand-built regression; ⛔ as a packaged estimator |
| ex10_1_johansen | Johansen trace test on (mp, y, R) *(guess)* | `sp.johansen(d, ["mp","y","R"], lags=p, trend="c")` | `vecrank mp y R, lags(p)` | ✅ |

Effort: M.

## Book-specific pitfalls

- **The vignettes' HAC call.** `vcovHAC(mkt_eff, lag = 4, prewhite = FALSE)`
  does not take `lag`. It ignores it and picks an Andrews bandwidth with a
  quadratic-spectral kernel. The vignette's SEs are therefore not 4-lag
  Newey–West. Compare StatsPAI with `newey, lag(4)` and note the R
  difference in `PARITY_NOTES`.
- **Hayashi's Table 6.2 SEs.** The forecast error is MA(4) by construction.
  Hayashi's estimator (Section 6.6) is probably the unweighted (truncated)
  one, not Bartlett. If the book confirms this, the book's SEs cannot be
  matched by StatsPAI (gap above), only by `ivreg2, kernel(truncated)`.
- **systemfit and Stata.** systemfit's SUR uses an unscaled residual
  covariance (÷N), and so does Stata `sureg` (`dfk` is off by default). Keep
  both on the defaults. With `restrict.matrix`, systemfit estimates a
  constrained FGLS, Stata's `sureg, constraints()`.
- **Weekly overlapping data (ch06).** Rows must stay in date order for HAC.
  `date` is a string in the CSV: parse it and sort.
- **pwt** is a balanced 125 × 26 panel with gaps in `savings_rate` for some
  countries. Islam's sample is 98 non-oil countries. Filter as the book
  does before averaging.
- **lothiantaylor and moneydemand** have no date column in some versions;
  `hy_data` adds `year`. Check it.

## StatsPAI gaps found while planning

- `sp.sureg` cannot impose linear (cross-equation) constraints. Stata's
  equivalent is `sureg, constraints()`.
- There is no truncated or Hansen–Hodrick kernel for HAC standard errors
  (`robust=` accepts `hac`/`newey` (Bartlett) and `ewc`). Stata's
  equivalent is `ivreg2, kernel(truncated)`.
- There is no dynamic OLS (Stock–Watson) or other single-equation
  cointegrating-regression estimator (no DOLS, FMOLS or CCR).

## Suggested order

1. ch06 (S; the vignette exists and the HAC options are known).
2. ch04 (M; the unrestricted SUR first, then the constrained table, Stata
   only).
3. ch09 (S), then ch10 (M).
4. ch05 last (M; the specification is a guess until checked against the
   book).
