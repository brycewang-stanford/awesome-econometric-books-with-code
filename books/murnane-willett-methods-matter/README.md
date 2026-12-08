# Murnane and Willett, *Methods Matter* — in StatsPAI

<img src="cover.jpg" alt="Cover of Methods Matter" width="180" align="right">

Richard J. Murnane and John B. Willett, *Methods Matter: Improving Causal
Inference in Educational and Social Science Research* (Oxford University
Press, 2011). Examples: <https://stats.oarc.ucla.edu/other/examples/methods-matter/>.
The examples of UCLA's textbook pages are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 185 of 188 results identical, 3 differ — two StatsPAI
1.47.0 problems that are fixed on StatsPAI's main branch, where all 188
are identical.** Full report: [`parity/PARITY.md`](parity/PARITY.md);
notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-murnane-willett-methods-matter-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-murnane-willett-methods-matter-done.md).
The porting plan is [`PORTING.md`](PORTING.md).

## Run it

```bash
pip install statspai jupytext
python mwm_data.py            # downloads the data once; writes the Chapter 12 bootstrap draws
python ch12_catholic.py       # or open notebooks/ch12_catholic.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata && stata-mp -b do ch12.do`
after `python mwm_data.py`); Chapter 9's optional `rdrobust` example needs
`rdrobust` (SSC) and Chapter 12 needs Becker and Ichino's `pscore`, `atts`
and `attnd` (`net install st0026_2, from(http://www.stata-journal.com/software/sj5-3)`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [A randomized experiment: New York vouchers](ch04_vouchers.py) | [ipynb](notebooks/ch04_vouchers.ipynb) | [do](stata/ch04.do) | 4/4 ✅ |
| 7 | [A cluster-randomized experiment: Success for All](ch07_sfa.py) | [ipynb](notebooks/ch07_sfa.ipynb) | [do](stata/ch07.do) | 17 ✅ · 2 ❌ |
| 8 | [A natural experiment with survey weights: Dynarski](ch08_dynarski.py) | [ipynb](notebooks/ch08_dynarski.ipynb) | [do](stata/ch08.do) | 6 ✅ · 1 ❌ |
| 9 | [Regression discontinuity: Maimonides' rule](ch09_class_size.py) | [ipynb](notebooks/ch09_class_size.ipynb) | [do](stata/ch09.do) | 15/15 ✅ |
| 10 | [Instrumental variables, 2SLS and 3SLS: Dee](ch10_dee.py) | [ipynb](notebooks/ch10_dee.ipynb) | [do](stata/ch10.do) | 30/30 ✅ |
| 11 | [A lottery with imperfect compliance: Colombia](ch11_colombia.py) | [ipynb](notebooks/ch11_colombia.ipynb) | [do](stata/ch11.do) | 10/10 ✅ |
| 12 | [Selection on observables: Catholic schools](ch12_catholic.py) | [ipynb](notebooks/ch12_catholic.ipynb) | [do](stata/ch12.do) | 103/103 ✅ |

UCLA has pages for Chapters 4 and 7–12 only. Every number printed on these
pages is reproduced except the two bootstrap standard errors of `atts`,
which come from Stata's random numbers: here both programs use the same 50
resamples drawn by NumPy, so the bootstrap standard errors are compared
exactly instead.

What the differences are:

- ❌ `ex7_2`, `ex7_2_var`: **StatsPAI difference** — `sp.panel(method="re")`
  fails on an intercept-only model (`wattack ~ 1`, Stata `xtreg wattack, re`)
  with `ValueError: No objects to concatenate`. Fixed on StatsPAI main.
- ❌ `ex8_4_lincom`: **StatsPAI difference** — `sp.lincom` refuses a survey
  regression, whose result carries no covariance matrix. Fixed on StatsPAI
  main. The same number is computed in 1.47.0 by reparametrising the model
  (`ex8_4_reparam`, ✅).

Decisions taken in the port:

- **Reconstructed conditions.** The saved UCLA pages lost every `<...`
  (HTML stripping): Chapter 9's `if size>=36 & size` is `size<=41`, and so
  on. The windows were recovered from the printed N; see
  [`ch09_class_size.py`](ch09_class_size.py).
- **Stata 10 commands** (`ivreg`, `xtreg ..., i()`, `xi:`) are written in
  Stata 18 syntax in the do-files (`ivregress 2sls ..., small`, `xtset` +
  `xtreg, re`, factor variables); the numbers are the same.
- **Structural zeros.** First-stage and 3SLS coefficients that are zero in
  theory (Chapter 10) are printed as 1e-15 noise by both programs; both
  sides write values below 1e-10 as 0 before the comparison.
- **Added.** Chapter 9 adds a local-linear `rdrobust` estimate at the
  cut-off, which is not on the page.

Not covered: graphs (box plots, scatter plots, histograms, kernel
densities); `tabulate fatherdec yearsr` (counts); the listing of the matched
pairs of Chapter 12 (`pickdat3`); per-cell t tests in Chapter 12 whose
differences are compared as regression slopes; repeated fits that print the
same numbers under factor-variable names (`offer##fatherdec`,
`first##larger`).

## Data

```bash
pip install -r ../../requirements.txt
python mwm_data.py      # downloads the data once into ~/.cache/mwm-data
```

```python
from mwm_data import read
df = read("ch4_nyvoucher")
```

UCLA's Office of Advanced Research Computing distributes the book's data with
the authors' permission: one zip file of Stata data sets
(<https://stats.oarc.ucla.edu/wp-content/uploads/2016/02/stata_data.zip>).
[`mwm_data.py`](mwm_data.py) downloads it once into `~/.cache/mwm-data`
(or `$MWM_CACHE`). UCLA's certificate chain ends in a root that macOS's
`/etc/ssl/cert.pem` lacks; when Python refuses it, the module takes the
Wayback Machine's copy of the same zip file (snapshot of 27 July 2024).
`python mwm_data.py` also writes the 50 bootstrap resamples of Chapter 12
(`boot_counts`, seeds 53156 and 7492) to `~/.cache/mwm-data/csv/` for the
Stata reference run; the chapter script draws the same ones itself.

| Data set | Chapter | Rows × cols |
|---|---|---|
| `ch4_nyvoucher` | 4: New York Scholarship Program, vouchers and achievement | 521 × 4 |
| `ch7_sfa` | 7: Success for All, randomized by school | 2,334 × 6 |
| `ch8_dynarski` | 8: Dynarski, Social Security student benefit and college | 3,986 × 8 |
| `ch9_angrist` | 9: Angrist and Lavy, class size (Maimonides' rule) | 2,019 × 4 |
| `ch10_dee` | 10: Dee, college attendance and civic engagement | 9,227 × 8 |
| `ch11_colombia_voucher` | 11: Colombia PACES secondary-school vouchers | 1,171 × 6 |
| `ch12_catholic` | 12: Catholic high schools and achievement (NELS:88) | 5,671 × 25 |

## Original code

[`original/`](original/): the book has no code files of its own. These are
UCLA's textbook-example pages, written with the authors' help, saved as text
(commands with their output): `stata/` for chapters 4 and 7–12, `sas/` for
chapters 4 and 7–11. 13 files.

## Gaps

- UCLA has pages and data for chapters 4 and 7–12 only; any analyses in the
  other chapters have no published data or code.
- UCLA also offers the data in SAS format (`sas_mm_data.zip`); it is not
  used.
