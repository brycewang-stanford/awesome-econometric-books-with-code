# Long & Freese, *Regression Models for Categorical Dependent Variables Using Stata* (3rd edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of Regression Models for Categorical Dependent Variables Using Stata" width="180" align="right">

J. Scott Long and Jeremy Freese, *Regression Models for Categorical
Dependent Variables Using Stata*, 3rd edition (Stata Press, 2014). The
authors' do-files (`spost13_do`) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI), chapter by
chapter, and checked against Stata 18 with SPost13, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 400 of 407 results identical, 3 within 1e-2, 4 differ (each one explained: in 3 only N differs, because Stata counts 34 zero-weight survey rows with missing values; 1 is perfect prediction).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python lf_data.py                  # downloads the book's 14 data sets once
python ch07_ordinal.py             # or open notebooks/ch07_ordinal.ipynb
```

**Where the data come from.** The SPost web site at Indiana University is
gone. Its 2019 snapshot in the Internet Archive still serves the
`spex_data` and `spost13_do` packages. [`lf_data.py`](lf_data.py)
downloads the data from it into `~/.cache/spost13` (or `$SPOST13_CACHE`),
checks the SHA-256 of each file, and widens Stata's byte and int columns to
int64: `age ** 2` overflows silently in `int8`. The reference runs in
[`stata/`](stata/) read the same cache. The authors' do-files are kept
unchanged in [`original/`](original/).

**SPost in Python.** SPost's `mtable`, `mgen` and `mchange` are front ends
to `margins`; `fitstat` is `sp.fitstat`, and `listcoef` is computed from the
estimates. After `logit` and `probit` the scripts use `sp.margins`,
`sp.margins_at`, `sp.predictions`, `sp.avg_comparisons` and
`sp.hypotheses`. After `ologit`, `mlogit` and the count models StatsPAI
1.47.0 did not offer these, so [`lffit.py`](lffit.py) computes the
predicted probabilities and changes from the StatsPAI estimates and their
covariance matrix (StatsPAI 1.48.0 now has most of them; the scripts keep
`lffit`). Its classes `Ordinal`, `Multinomial` and `Count` use
delta-method standard errors, as `margins` does. The Stata runs export `mchange`'s `r(table)`
and the `margins` behind each `mtable` / `mgen`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Introduction to Stata, and the tutorial](ch02_stata_basics.py) | [ipynb](notebooks/ch02_stata_basics.ipynb) | [do](stata/ch02.do) | 25/25 ✅ |
| 3 | [Estimation, testing and fit](ch03_estimation_testing.py) | [ipynb](notebooks/ch03_estimation_testing.ipynb) | [do](stata/ch03.do) | 51 ✅ · 3 ❌ |
| 4 | [Methods of interpretation](ch04_interpretation.py) | [ipynb](notebooks/ch04_interpretation.ipynb) | [do](stata/ch04.do) | 60/60 ✅ |
| 5 | [Binary outcomes: estimation, testing and fit](ch05_binary_estimation.py) | [ipynb](notebooks/ch05_binary_estimation.ipynb) | [do](stata/ch05.do) | 30/30 ✅ |
| 6 | [Binary outcomes: interpretation](ch06_binary_interpretation.py) | [ipynb](notebooks/ch06_binary_interpretation.ipynb) | [do](stata/ch06.do) | 55/55 ✅ |
| 7 | [Ordinal outcomes](ch07_ordinal.py) | [ipynb](notebooks/ch07_ordinal.ipynb) | [do](stata/ch07.do) | 63 ✅ · 1 ❌ |
| 8 | [Nominal outcomes](ch08_nominal.py) | [ipynb](notebooks/ch08_nominal.ipynb) | [do](stata/ch08.do) | 58 ✅ · 2 ⚠️ |
| 9 | [Count outcomes](ch09_count.py) | [ipynb](notebooks/ch09_count.ipynb) | [do](stata/ch09.do) | 58 ✅ · 1 ⚠️ |

Chapter 1 has no code. The tutorial (`tutorial.do`) is at the end of
Chapter 2, whose results are numbered by the steps of the do-file
(`sec2_1_…` to `sec2_5_…`).

What the differences are:

- `sec3_1_svy`, `_wt`, `_clwt`: the coefficients and standard errors are
  identical; only N differs. `sp.svydesign` keeps the 1,513 zero-weight
  respondents, N = 18,341 complete rows. Stata's `svy` also puts in
  `e(sample)` the 34 zero-weight rows with a missing outcome or education
  (e(N) = 18,375). They carry no weight, so nothing else changes.
- `sec7_3_college`: perfect prediction. The indicator's coefficient has no
  finite MLE (StatsPAI 34.9, Stata 35.5); the other seven agree to 1e-6.
- `sec8_10_asmprobit_ind`, `sec8_10_asmprobit` (⚠️): Stata's `asmprobit`
  maximizes a simulated likelihood; `sp.mprobit` integrates by quadrature.
  For the unstructured model the exact likelihood (bivariate normal,
  computed in the script) is −79.90538 at StatsPAI's estimates and
  −79.90540 at Stata's: StatsPAI is at the maximum. Estimates differ by up
  to 1.8e-4 (independent errors) and 7.7e-3 (the covariance parameter
  `l2_1`).
- `sec9_7_zip` (⚠️): an inflation coefficient of 0.00127 (z = 0.01)
  differs by 2e-6 in absolute terms; the log likelihoods agree.

Not ported: `mlogtest, lrcombine` and the constrained `mlogit` (no
constraints in `sp.mlogit`), the IIA tests `mlogtest, hausman` and
`smhsiao`, `slogit` and `rologit` (no StatsPAI estimator), `estat mfx`
after `asclogit` (marginal effects at the means or at given values;
`sp.margins` after `sp.clogit(alt=)` gives average effects only),
`countfit` (no StatsPAI counterpart), and the `seqlogit` example that the
authors left commented out. Not compared: graphs (redrawn with matplotlib),
`list`, `codebook` and label commands.
