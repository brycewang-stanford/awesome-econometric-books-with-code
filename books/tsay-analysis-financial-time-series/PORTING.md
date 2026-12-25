# Porting plan: Tsay, *Analysis of Financial Time Series* (3rd ed., Wiley, 2010)

Status: done (2026-12-08, StatsPAI 1.47.0): 95 compared, 86 ✅, 5 ⚠️,
4 ❌, 0 🎲; since 2026-12-25 112 compared, all ✅ (see `parity/PARITY.md` and the book's README).

## Scope

- **Book's code.** The book's page has RATS, SCA, R and Fortran programs
  for Chapters 4, 5, 6, 7, 8 and 10 (20 files, kept in `original/` through
  `tools/fetch_original.py`). Chapters 1–3, 9 and 11 have no code. The
  examples are ported from the text.
- **Data module.** `af_data.py` downloads 35 public text files from
  `https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/`
  into `~/.cache/afts-data` (`$AFTS_CACHE`) and writes the CSV copies that
  the do-files read. No file needs a login.
- **Ported.** Chapters 1 (Table 1.2), 2 (ACF and Ljung–Box tests, AR/MA/ARMA,
  unit roots, seasonal models, regression with time-series errors), 3 (ARCH
  tests, ARCH/GARCH/GARCH-M/EGARCH/TGARCH), 6 (μ and σ of a geometric
  Brownian motion), 7 (Example 7.3, AR-GARCH VaR), 8 (VAR, order selection,
  Johansen, VECM, pairs trading), 9 (market model, PCA, ML factor analysis)
  and 11 (local level model).
- **Not ported.** Chapters 4, 5, 10 and 12, and the parts of the other
  chapters that StatsPAI 1.47.0 cannot fit (README, "Not covered"). As
  PORTING.md asks, no new StatsPAI API was used: the missing features are
  recorded in the problem report, section C.

## Decisions

- The ids are `sec<ch>_<section>_...`, because the book numbers few of its
  examples; `ex7_3` and `ex8_4`/`ex8_6` follow the book's example numbers.
- The EGARCH of Example 3.4 uses the IBM column of `m-ibmvwewsp2603.txt`
  (the first 864 months), because `m-ibmvwew2697.txt` lacks two IBM months.
- Stata's `arch` uses `$tight` (`technique(nr) nrtolerance(1e-7)` with
  `vce(oim)`). The EGARCH starts from a neutral `from()`, because Stata's
  default start gives a lower local maximum.
- Example 7.3 fits AR(2) means and estimates the t degrees of freedom on
  both sides, and (since StatsPAI 1.48.0, `sp.garch(fixed=)`) the RATS
  programs' own models as well: lag 2 only, ν = 5 fixed.
