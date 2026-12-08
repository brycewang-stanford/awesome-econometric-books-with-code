# Porting plan: Huber, *Causal Analysis* (2023)

Status: **done** (2026-12-08). 9 scripts (ch03–ch11), 48 results compared with Stata 18:
39 ✅ · 4 ⚠️ · 4 ❌ · 1 🎲. Tested with StatsPAI 1.48.0. See the book README.

## Scope

- Book's code: the author's R, Python and Stata examples from his page at the University of
  Fribourg, saved by `tools/fetch_original.py` as `original/causal_analysis_R_examples.R`,
  `causal_analysis_python_examples.py` and `causal_analysis_stata_code.do`. They are later
  versions of the R examples PDF on the MIT Press page (53 examples there, one printed twice;
  52 in the text files). The R code is what the book prints; the Stata code is the reference run,
  changed where it computes something other than the R code (each do-file's header lists the
  changes).
- Example ids follow the author's numbering: `ex<chapter>_<example>`, e.g. `ex4_13` is R
  example 13 in chapter 4. Chapters 1–2 have no code.
- Data: the data sets of the R packages the examples load, read from the CRAN source tarballs
  of fixed versions (`causalweight`, `Matching`, `COUNT`, `datarium`, `localIV`, `wooldridge`,
  `did`, `rdrobust`, `RDHonest`, `bunching`), and `california_prop99.csv` from
  `synth-inference/synthdid` at a fixed commit (`hca_data.py`). They equal the CSVs of the
  author's `data.zip`. `python hca_data.py` writes them as CSV for the do-files.
- Bootstraps (examples 3, 11, 12, 18, 19, 35): the resamples are drawn once with NumPy
  (`hcafit.boot_indices`) and written as frequency weights for the do-files.

## Coverage

| Ch. | R examples | Ids | Result |
|---|---|---|---|
| 3 | 1–6 (means, HC3 OLS, bootstrap, kernel regression) | `ex3_*` | ✅; ❌ `ex3_5_bw` (npregress CV bandwidth) |
| 4 | 7–21 (matching, IPW, CBPS, DR, QTE) | `ex4_*` | ✅, ⚠️ (bootstrap SEs); ❌ `ex4_13`, `ex4_21` |
| 5 | 25–32 (DML, causal forest, policy tree) | — | not compared (random splits and learners) |
| 6 | 33–37 (Wald, 2SLS, `lateweight`, IV-DML, MTE) | `ex6_33`–`ex6_35` | ✅; 36–37 not compared |
| 7 | 38, 40, 41 (DiD, Callaway–Sant'Anna, CiC) | `ex7_*` | ✅; ❌ `ex7_41` (Stata `cic`) |
| 8 | 42–43 (SDID, SC) | `ex8_*` | ✅ (point estimates) |
| 9 | 44–48 (sharp/fuzzy RDD, density test, RKD, bunching) | `ex9_44`–`ex9_47` | ✅; 48 not compared |
| 10 | 49–51 (worst-case and Lee bounds, Rosenbaum bounds) | `ex10_*` | ✅, 🎲 |
| 11 | 52 (two-stage randomization with interference) | — | not compared (no Stata code) |

Not covered: 20 (`sp.dose_response` refuses the data), 22–24 (`dyntreatDML`, `medDML`),
39 (`didweight`); the npreg gradient of example 5; `ATEbounds`' Bonferroni intervals.
