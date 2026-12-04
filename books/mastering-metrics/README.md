# Angrist and Pischke, *Mastering 'Metrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Mastering 'Metrics" width="180" align="right">

Joshua D. Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics: The Path from
Cause to Effect* (Princeton University Press, 2014). Every table and figure
for which the authors publish data and Stata code
([masteringmetrics.com/resources](https://www.masteringmetrics.com/resources/))
is re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata: 425 / 427 results identical, and the other 2 are a Stata precision problem, not a StatsPAI one** (coefficients,
standard errors, N, test statistics, weighted means and counts; relative
difference ≤ 1e-4, mostly ≤ 1e-10). Full report:
[`parity/PARITY.md`](parity/PARITY.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai pyreadr jupytext
python mm_data.py                         # downloads the book's data once (about 70 MB)
python ch06_returns_to_schooling.py       # or open notebooks/ch06_returns_to_schooling.ipynb
```

[`mm_data.py`](mm_data.py) downloads the book's own zip files from Princeton
University Press, unpacks the data (some sit in a zip inside the zip) and
caches them in `~/.cache/mastering-metrics-data` (or `$MM_CACHE`). The
do-files read the same cache, so run `python mm_data.py` before Stata.

The Twinsburg twins file of Table 6.2 is hosted by Princeton DataSpace behind
a browser check. `mm_data.py` takes the identical data shipped in the
[`masteringmetrics`](https://github.com/jrnold/masteringmetrics) R package
(read with `pyreadr`) and writes them to `pubtwins.dta`; the Stata run uses
that file too, and reproduces the book's Table 6.2 exactly.

## Chapters

| Ch. | Topic | Tables and figures (the book's do-files) | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Randomized trials](ch01_randomized_trials.py) | 1.1 NHIS insured vs uninsured couples; 1.3 RAND HIE balance; 1.4 RAND HIE spending and health | [ipynb](notebooks/ch01_randomized_trials.ipynb) | [do](stata/ch01.do) | 130/130 ✅ |
| 3 | [Instrumental variables](ch03_instrumental_variables.py) | 3.3 Minneapolis Domestic Violence Experiment: assigned vs delivered treatment, first stage | [ipynb](notebooks/ch03_instrumental_variables.ipynb) | [do](stata/ch03.do) | 26/26 ✅ |
| 4 | [Regression discontinuity](ch04_regression_discontinuity.py) | Figures 4.2, 4.4, 4.5 and Table 4.1: the minimum legal drinking age and mortality | [ipynb](notebooks/ch04_regression_discontinuity.ipynb) | [do](stata/ch04.do) | 36/36 ✅ |
| 5 | [Differences-in-differences](ch05_differences_in_differences.py) | Figures 5.1–5.3 Mississippi bank failures; Tables 5.2–5.3 MLDA DD with state trends, weights and beer taxes | [ipynb](notebooks/ch05_differences_in_differences.ipynb) | [do](stata/ch05.do) | 87/87 ✅ |
| 6 | [The wages of schooling](ch06_returns_to_schooling.py) | 6.2 Twinsburg twins; 6.3 child labor law instruments; 6.4–6.5 and Figures 6.1–6.2 quarter of birth; Figures 6.3–6.4 last-chance exam | [ipynb](notebooks/ch06_returns_to_schooling.ipynb) | [do](stata/ch06.do) | 146/148 ✅ · 2 ⚠️ |

Not covered, because the data are not public: Chapter 2 (the college
admissions data of Dale and Krueger), Tables 1.5–1.6 (the Oregon Health
Insurance Experiment, behind an NBER login), and the KIPP lottery data of
Tables 3.1–3.2.

The do-files use only built-in Stata commands; the book's `outreg2`,
`estpost`, `mat2txt` and `frmttable` output is replaced by the
[`pex`/`psc`](../../tools/stata) exports.

## Where the StatsPAI code needed care

| Example | What | How the script handles it |
|---|---|---|
| Table 5.3 | The book's code writes `beertax`; the variable is `beertaxa`, which Stata finds as an abbreviation | The formula names `beertaxa` |
| Tables 5.2–5.3, 6.3 | State trends (`i.state*year`) are collinear with the year dummies; Stata and StatsPAI drop different columns | Only the reported coefficients are compared; they do not depend on the dropped column |
| Table 1.4 | `gen` makes single-precision variables, so the CPI-inflated amounts are floats | `.astype("float32")` |
| 6.2, 6.4–6.5 | `ivregress` reports large-sample statistics | `small=False` |

## The two ⚠️: Stata loses precision, StatsPAI does not

Table 6.3 with state trends (`i.sob#c.yob`, year of birth 1900–1949 times 48
state dummies) is a badly conditioned 2SLS. Stata's `ivregress` reports
0.399472 (SE 0.360590); StatsPAI reports 0.399353 (SE 0.360385). Stata's own
two-step `regress` run gives 0.399353 with or without centring `yob`, and with
`yob` centred `ivregress` drops the instruments as collinear and refuses the
model. The do-file therefore also runs the same 2SLS after partialling out the
controls (Frisch–Waugh–Lovell), a well-conditioned computation:
StatsPAI matches it to 8e-10 (coefficient) and 5e-8 (SE). The ⚠️ stays in the
report, with this note.

StatsPAI issues found in this book are written up in
[StatsPAI问题汇总-mastering-metrics-done.md](../../StatsPAI-problems/StatsPAI问题汇总-mastering-metrics-done.md).
