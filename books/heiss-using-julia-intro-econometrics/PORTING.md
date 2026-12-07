# Porting plan: Heiss & Brunner, *Using Julia for Introductory Econometrics* (2023)

Status: nearly done. Another agent has written all 18 chapter scripts
(`ch01`–`ch18`, 258 example ids) and all 18 do-files. The Stata logs and
`parity/stata_results/ch01–ch12.csv` exist. What is left:
- the Stata runs for ch13–ch18;
- the parity check;
- `PARITY.md`;
- the notebooks and the README update.

The book is the Julia edition of Heiss's Wooldridge companion. The port
reuses the Python and R editions' work in this repo
(`books/heiss-using-python-intro-econometrics/`, parity 285/285).

## Scope

- **Book's code.** `original/JlSource/01`–`19`, 204 `.jl` files by
  Heiss and Brunner. Every `.jl` file in Chapters 2–18 is cited by name in
  a script (checked: none missing).
- **Not ported.**
  - Chapter 1: Julia language basics (functions, loops, arrays, dicts,
    plots, I/O). 20 such files are not cited; the data and statistics
    parts of Chapter 1 are ported.
  - Chapter 19 (`ultimate-calcs*.jl`): project-workflow examples.
- **Data module.** `hj_data.py`:
  - The Wooldridge data sets, the same list as `hp_data`.
  - The `EXTERNAL` files: Heiss's sales files and CPS1985 from Rdatasets,
    pinned at commit 1dcc2bf5.
  - Cache: `~/.cache/heiss-julia-data`, or `HEISS_JULIA_CACHE`.
  - `save_draws()` writes the simulation draws for Stata.
- **Size.** 18 scripts and 258 ids. All are ✅ by design: the simulations
  save their draws for Stata, so no 🎲 is needed so far. ⛔: none in the
  scripts.

## What is reused and what is new

- **Reused from the Python edition.** The script layout and most example
  ids (same Wooldridge examples, same ids). The do-file helpers are
  copied: `hc0.ado`, `pbscale.ado`, `plc.ado`, `pnum.ado`, `ppred.ado`,
  `pterm.ado`; `hj_setup.do` points at the Julia data cache.
- **Julia-only examples**, i.e. ids the Python edition does not have:

  | Id | Script | Source | What it is |
  |---|---|---|---|
  | `ex4_8_ftest`, `ex4_8_fpval` | ch04 | `Example-4-8-2.jl` | F test by hand |
  | `sec6_1_scaling_pds` | ch06 | `Data-Scaling.jl` | Scaling with pounds |
  | `sec8_1_wls_hc0` | ch08 | `WLS-Robust.jl` | Manual HC0 SEs for WLS (`hc0.ado`) |
  | `ex10_4_lrp_reg` | ch10 | `Example-10-4-cont.jl` | Long-run propensity by reparameterised regression |

  Chapter 14 is reorganised around `Example-Dummy-CRE.jl` and
  `Example-CRE.jl` (9 ids against Python's 19). Chapter 16's 2SLS files
  give 5 ids.
- **Python-only ids that the Julia book lacks** are dropped on purpose.
  The counts differ in ch02, ch06–ch10, ch12, ch14 and ch17.

## Chapter plan

Remaining work per script. Every script and do-file exists.

| Script | Ids | Do-file | Stata log / parity CSV | To do |
|---|---|---|---|---|
| ch01_introduction.py | 16 | ch01.do | yes | compare, notebook |
| ch02_simple_regression.py | 22 | ch02.do | yes | compare, notebook |
| ch03_multiple_regression.py | 14 | ch03.do | yes | compare, notebook |
| ch04_inference.py | 19 (the do-file has 18) | ch04.do | yes | `ex4_8_ci95` and `ex4_8_ci99` are in the script but not in the do-file; add them to ch04.do (`lincom`/`r(lb)`, `r(ub)`) or drop them from the parity set |
| ch05_asymptotics.py | 8 | ch05.do | yes | compare |
| ch06_further_issues.py | 21 | ch06.do | yes | compare |
| ch07_qualitative.py | 11 | ch07.do | yes | compare |
| ch08_heteroskedasticity.py | 26 | ch08.do | yes | compare |
| ch09_specification.py | 15 | ch09.do | yes | compare |
| ch10_time_series.py | 10 | ch10.do | yes | compare |
| ch11_time_series_further.py | 5 | ch11.do | yes | compare |
| ch12_serial_correlation.py | 12 | ch12.do | yes | compare |
| ch13_pooled_panel.py | 9 | ch13.do | **no** | run the do-file, compare |
| ch14_panel_methods.py | 9 | ch14.do | **no** | run, compare |
| ch15_instrumental_variables.py | 13 | ch15.do | **no** | run, compare |
| ch16_simultaneous_equations.py | 5 | ch16.do | **no** | run, compare |
| ch17_limited_dependent.py | 30 | ch17.do | **no** | run, compare (ML models: tolerances) |
| ch18_advanced_time_series.py | 13 | ch18.do | **no** | run, compare (unit roots, ECM) |

The StatsPAI functions are already chosen in the scripts. The
heaviest-tested mappings are those in the Python edition's
`stata/ch*.do`:
- `sp.regress`;
- `sp.panel(method="fe"/"re"/"pooled"/"fd")`;
- `sp.ivreg`;
- `sp.logit` / `sp.probit` / `sp.tobit` / `sp.poisson` / `sp.truncreg` /
  `sp.heckman`;
- `sp.unitroot`;
- `sp.engle_granger`.

## Book-specific pitfalls

- **Data cache.** `hj_setup.do` must read the Julia cache
  (`~/.cache/heiss-julia-data`), not the Python edition's `hp` cache. The
  files are the same, but a stale path will pass silently if the other
  cache exists.
- **Julia formulas.** In `Example-14-2.jl` the formula lists `d81` and
  `d81 & educ` twice, and Julia keeps one of each. The script notes this;
  keep the Stata term order the same as the script's (see the
  collinear-parity rule).
- **Julia's GLM.jl** reports z-based p-values for GLMs and t-based ones
  for OLS, as Stata does. Econometrics.jl's RE is Swamy–Arora, the same as
  `xtreg, re`.
- **Simulations** (ch01, ch02 and the other chapters that draw) use
  Julia's `Random.seed!`. Python cannot reproduce those draws; the scripts
  use the same seed numbers with NumPy, and `save_draws()` writes the
  draws for Stata. The numbers then differ from the book
  but match Stata; say so in `PARITY_NOTES`.
- **ch17**: `ppred.ado` handles predictions at given covariates. Check the
  partial-effect averages (`margins`) against the scripts' definitions.

## StatsPAI gaps found while planning

None new. The Python edition already filed its gaps in
`StatsPAI-problems/`. File only differences that show up in ch13–ch18.

## Suggested order

1. Run `stata/ch13.do`–`ch18.do`. Each is short; ch17 and ch18 are the
   longest.
2. `tools/compare.py` for all 18 chapters; fix the ch04 count mismatch.
3. Write `PARITY.md`, the notebooks and the README.

Effort: S overall (M for ch17).
