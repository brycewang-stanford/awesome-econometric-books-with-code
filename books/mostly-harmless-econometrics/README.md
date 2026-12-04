# Angrist and Pischke, *Mostly Harmless Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Mostly Harmless Econometrics" width="180" align="right">

Joshua D. Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics:
An Empiricist's Companion* (Princeton University Press, 2009). The tables
and figures for which the data are public are re-estimated with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 1,376 of 1,379 results identical.** The other 3 are
quantile regressions with no unique solution, where Stata and StatsPAI pick
different minimizers with the same objective value (see below). Results
compared: coefficients, standard errors, N, test statistics, means, counts
and Monte Carlo summaries; relative difference ≤ 1e-4, mostly ≤ 1e-10. Full
report: [`parity/PARITY.md`](parity/PARITY.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python mhe_data.py                        # downloads the data once (about 40 MB)
python ch06_regression_discontinuity.py   # or open notebooks/ch06_regression_discontinuity.ipynb
```

[`mhe_data.py`](mhe_data.py) downloads the files from the authors' archives
at MIT ([MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive),
[Angrist Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/angrist-data-archive))
and David Autor's archive, and caches them in `~/.cache/mhe-data` (or
`$MHE_CACHE`). It also fetches the ado files the authors' code calls
(`moulton`, `brl`, `mmoulton_post.do`), and draws once, with a fixed seed,
the simulated data of Figure 6.1.1 and Table 8.1.1, so both programs work on
the same numbers. Run `python mhe_data.py` before the do-files.

## Chapters

| Ch. | Topic | Tables and figures | Code it follows | Notebook | Stata | Parity |
|---:|---|---|---|---|---|:-:|
| 2 | [The experimental ideal](ch02_experimental_ideal.py) | Table on p. 13 (NHIS); Tables 2.2.1–2.2.2 (Tennessee STAR) | `page13.do`, `krueger.do` | [ipynb](notebooks/ch02_experimental_ideal.ipynb) | [do](stata/ch02.do) | 37/37 ✅ |
| 3 | [Making regression make sense](ch03_making_regression_make_sense.py) | Figures 3.1.2–3.1.3 (the CEF of earnings); Tables 3.3.2–3.3.3 (NSW, Dehejia–Wahba) | `Dehejia-Wahba.do` | [ipynb](notebooks/ch03_making_regression_make_sense.ipynb) | [do](stata/ch03.do) | 157/157 ✅ |
| 4 | [Instrumental variables in action](ch04_instrumental_variables.py) | Figure 4.1.1, Tables 4.1.1, 4.1.2, 4.6.2 (quarter of birth: 2SLS and LIML with up to 180 instruments); Table 4.4.1 (JTPA) | community code (`ivreg2` → `ivregress`) | [ipynb](notebooks/ch04_instrumental_variables.ipynb) | [do](stata/ch04.do) | 168/168 ✅ |
| 5 | [Differences-in-differences](ch05_differences_in_differences.py) | Table 5.2.1 (Card–Krueger); Table 5.2.2 (Card 1992); Figure 5.2.3 (German short school years); Figure 5.2.4 (Autor 2003) | `xstate.sas`, `graderep.do`, Autor's Table 7 program | [ipynb](notebooks/ch05_differences_in_differences.ipynb) | [do](stata/ch05.do) | 193/193 ✅ |
| 6 | [Regression discontinuity](ch06_regression_discontinuity.py) | Figures 6.1.1, 6.1.2 (Lee 2008), 6.2.1; Table 6.2.1 (Maimonides' rule, Moulton standard errors) | `AngristLavy_Table2.do`, `_Table4.do`, `mmoulton_post.do` | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 655/655 ✅ |
| 7 | [Quantile regression](ch07_quantile_regression.py) | Table 7.1.1 (1980–2000 censuses); Table 7.2.1, quantile regressions (JTPA) | community code | [ipynb](notebooks/ch07_quantile_regression.ipynb) | [do](stata/ch07.do) | 38/41 ✅ · 2 ⚠️ · 1 ❌ (not unique) |
| 8 | [Nonstandard standard errors](ch08_nonstandard_standard_errors.py) | Table 8.1.1 (Monte Carlo of robust standard errors); Table 8.2.1 (STAR: robust, Moulton, clustered, BRL, group means) | `mc_robust.do`, `krueger.do` | [ipynb](notebooks/ch08_nonstandard_standard_errors.ipynb) | [do](stata/ch08.do) | 128/128 ✅ |

Not covered:

- **Data not public, or SAS-only:**
  - Table 3.2.1 (NLSY)
  - Table 3.3.1 (Angrist 1998, SAS data)
  - Tables 4.1.3, 4.4.2–4.4.3 and 4.6.1 (Vietnam draft lottery; Angrist–Evans census extracts as SAS files)
  - Table 5.2.3 (Besley and Burgess: the LSE data links are dead)
- **Simulated, not data:** the Monte Carlo Figures 4.6.1–4.6.3.
- **Matlab-only:** the quantile treatment effects of Table 7.2.1.
- **Bootstrap rows of Table 8.2.1:** Stata and Python draw different resamples.

How close the Stata run comes to the book:
- **Identical to the book:** the reproduced tables in Chapters 3–8. Examples:
  - Table 3.3.3: 1,794 (633) and −8,498 (712)
  - Table 4.6.2: LIML 0.539 (0.627) and 0.110 (0.015)
  - Table 6.2.1: −0.230 (0.092) and −0.443 (0.236), with Moulton standard errors
  - Table 7.1.1: 0.074 … 0.157
  - Table 8.2.1: 0.090, 0.222, 0.230, 0.232
- **Within a few hundredths of the book:** the STAR Tables 2.2.1–2.2.2. The public STAR file has no class identifiers, so `krueger.do` imputes them.
- **Reported standard errors differ:** the standard errors of the JTPA quantile regressions. The book's come from the authors' kernel-based Matlab routine; both programs here use Stata's default `qreg` standard errors.

## Where the StatsPAI code needed care

| Example | What | How the script handles it |
|---|---|---|
| Table 4.6.2 | With age in quarters and its square (up to 40,000), Stata's `ivregress liml` drops the constant and a year dummy and reports 0.154 instead of the book's 0.539 | Both programs use `(age − 160)/10` and its square: the same model, well conditioned. StatsPAI gets 0.5394 with either form |
| Table 4.1.2 | `sp.nlcom` does not take a `sp.sureg` result | The delta method is written out from `Σ ⊗ (X'X)⁻¹` |
| Tables 6.2.1, 8.2.1 | StatsPAI has no Moulton correction | [`moulton.py`](moulton.py) and `pischke_moulton()` in Chapter 8 follow `mmoulton_post.do` and `moulton.ado` line by line |
| Table 6.2.1 | `c_size` is stored as int16: `c_size**2` wraps around in pandas | squared as a float |
| Table 7.1.1 | `sp.regress` reports no root MSE | computed from the residuals as Stata does with `pweight`s |
| Tables 2.2.2, 5.2.3 | patsy puts `C(...)` terms before the numeric ones | the Stata commands list the factor variables first, so the terms line up |
| STAR (Ch. 2, 8) | `krueger.do` builds the percentile scores with `ipolate` and stores them as `float` | [`star.py`](star.py) reproduces each step, including the float storage |
| Table 3.3.3 | With only lagged earnings in the probit, the CPS-1 propensity screen leaves no one | reported as "no obs.", as the authors' program does |

## The three non-✅ results: no unique quantile regression

Table 7.2.1 without covariates regresses earnings on training status alone.
The quantile regression is then the difference of two group quantiles. With
τ × (number of trainees) an integer, every value between two adjacent order
statistics minimizes the check function, and Stata says "alternate solutions
exist". At τ = 0.25, 0.5 and 0.75 Stata and StatsPAI take different ends of
that interval (for example 3,298 against 3,278). The check-function value is
identical at both, and the standard errors agree to 1e-15. With the
covariates, the regressions the book reports, the two programs agree exactly.

StatsPAI issues found in this book are written up in
[StatsPAI问题汇总-mostly-harmless-econometrics-done.md](../../StatsPAI-problems/StatsPAI问题汇总-mostly-harmless-econometrics-done.md).
