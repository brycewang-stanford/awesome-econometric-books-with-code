# Porting plan: Cunningham, *Causal Inference: The Remix* (2026)

Status: **done** (2026-12-08). 9 scripts (ch03–ch11), 212 results compared with Stata 18:
207 ✅ · 0 ⚠️ · 0 ❌ · 5 🎲 (one permutation p-value; four Anderson–Rubin end points that
`twostepweakiv` finds on a 100-point grid). Tested with StatsPAI 1.47.0. See the book README and
`StatsPAI-problems/StatsPAI问题汇总-causal-inference-remix-done.md`.

## Scope

- Book's code: the Stata and R code printed in each chapter of the online edition
  (<https://mixtape.scunning.com/>), saved by `tools/fetch_original.py` as one `.do` and one `.R`
  file per chapter in `original/` (chapters 3–11; the other chapters print no code). The Stata code
  is the reference; the R code is read where it adds something (`att_gt`, `augsynth`).
- The 1st edition (*The Mixtape*, 2021) is ported in `books/causal-inference-mixtape/`. Where the
  Remix kept its code (judge fixed effects, `sasp`, the Texas synthetic control and its placebos),
  the scripts and do-files reuse that port with the Remix's section numbers as example ids.
- Data: Cunningham's GitHub repositories `scunning1975/mixtape` and
  `scunning1975/causal-inference-class`, pinned to one commit each in `rmx_data.py`.
- Simulations: drawn once with NumPy in `rmx_data.py`; `python rmx_data.py` writes them as CSV
  for the do-files, so both programs estimate on the same numbers.

## Coverage

| Section | Book code | Ids | Result |
|---|---|---|---|
| 3.3 | `perfect_doctor.do`, `bad_doctor.do` | `sec3_3_*` | ✅ |
| 3.6 | `giffen.do` (`areg`, four columns) | `sec3_6_giffen_c1`–`c4` | ✅ |
| 3.7 | `ri.do`, KS test, `thornton_ri.do` | `sec3_7_*` | ✅, 🎲 (Thornton p) |
| 4.2–4.3 | DAG simulations | `sec4_*` | ✅ |
| 5.4–5.10 | Titanic, `nnmatch`, FWL, NSW (`teffects`, IPW, trimming, falsification) | `sec5_*` | ✅ |
| 6.6 | `hansen1.do`, `hansen2.do` (`rddensity`, balance) | `sec6_6_*` | ✅ |
| 7.3 | `wald_2sls.do` | `sec7_3_*` | ✅ |
| 7.6 | `weakiv.do` (`weakivtest`, `twostepweakiv`) | `sec7_6_*` | ✅, 🎲 (AR set) |
| 7.7 | judge fixed effects (OLS, 2SLS, JIVE); `fish.do` | `sec7_7_*` | ✅, 🎲 (AR set) |
| 8.1 | `sasp` panel | `sec8_1_*` | ✅ |
| 9.2 | `equivalence.do`, `equivalence2.do` | `sec9_2_*` | ✅ |
| 9.3 | `na.do` | `sec9_3_*` | ✅ |
| 10.2 | triple-difference event study | — | not covered: data not distributed |
| 10.9, 10.13 | `csdid2` + `estat attgt/simple/group/calendar/event` on `baker.dta` | `sec10_9_*` | ✅ (analytic SEs; the book's `wboot` is random) |
| 11.1 | Texas `synth`, placebos, RMSPE ratios | `sec11_1_*` | ✅ |
| 11.3 | `texas_allsynth.do` | `sec11_3_*` | classic fit ✅; ridge bias correction not covered |

## Not covered

- 10.2: the triple-difference data are not distributed with the book.
- 11.3: `allsynth`'s ridge bias correction (no StatsPAI counterpart). `sp.augsynth` (the R code's
  `augsynth`) is shown without a Stata check.
- `twostepweakiv`'s two-step K and LC tests; `estat event`'s `Pre_avg`; `ksmirnov, exact`
  (StatsPAI 1.47.0; on main in 1.48.0).
- Pictures are not compared.
