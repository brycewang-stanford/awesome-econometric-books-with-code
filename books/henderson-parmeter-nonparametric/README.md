# Henderson and Parmeter, *Applied Nonparametric Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Nonparametric Econometrics" width="180" align="right">

Daniel J. Henderson and Christopher F. Parmeter, *Applied Nonparametric
Econometrics* (Cambridge University Press, 2015).
Book site: <https://www.the-smooth-operators.com/>.
The authors' R scripts are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time, wherever StatsPAI has the
estimator: one-dimensional kernel densities and kernel regressions at
given bandwidths, the local-linear cross-validation bandwidth, the
parametric benchmark models and their wild bootstraps. Most of the book
(kernel regression in several variables, discrete kernels, the authors'
plug-in bandwidth, nonparametric tests, semiparametric, IV and panel
estimators) has no StatsPAI function used here and is not covered.

**Parity with Stata (StatsPAI 1.63.0): 68 of 69 results identical, 1 within
1e-2 (the CES fit, on a flat ridge of the sum of squares).** Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python anp_data.py              # downloads the data once, writes CSV copies for Stata
python ch02_density_univariate.py   # or open notebooks/ch02_density_univariate.ipynb
```

The do-files in [`stata/`](stata/) read the CSV copies and the numbers the
Python scripts save in `<cache>/derived` (bandwidths and bootstrap
multipliers), so run `python anp_data.py` and the chapter's script before
its do-file (from inside `stata/`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 7/7 ✅ |
| 2 | [Univariate density estimation](ch02_density_univariate.py) | [ipynb](notebooks/ch02_density_univariate.ipynb) | [do](stata/ch02.do) | 32/32 ✅ |
| 4 | [Testing in density estimation](ch04_density_testing.py) (densities of the figures) | [ipynb](notebooks/ch04_density_testing.ipynb) | [do](stata/ch04.do) | 8/8 ✅ |
| 5 | [Regression](ch05_regression.py) (parametric models) | [ipynb](notebooks/ch05_regression.ipynb) | [do](stata/ch05.do) | 13 ✅ · 1 ⚠️ |
| 8 | [Regression with discrete covariates](ch08_mixed_regression.py) (parametric model) | [ipynb](notebooks/ch08_mixed_regression.ipynb) | [do](stata/ch08.do) | 5/5 ✅ |
| 9 | [Semiparametric regression](ch09_semiparametric.py) (parametric null models) | [ipynb](notebooks/ch09_semiparametric.ipynb) | [do](stata/ch09.do) | 2/2 ✅ |
| 10 | [Instrumental variables](ch10_iv.py) (parametric IV) | [ipynb](notebooks/ch10_iv.ipynb) | [do](stata/ch10.do) | 1/1 ✅ |

How the results are compared:

- Kernel estimates are compared at every sample point (a density or a fit
  with n values is one result). The book's Epanechnikov kernel,
  0.75(1 − u²), is `kernel="epanechnikov"` in StatsPAI and `epan2` in Stata.
- Bandwidths. The local-linear LSCV bandwidth of Chapter 1 is StatsPAI's
  `sp.lpoly(bandwidth="cv")`, checked against Stata's `npregress kernel`
  (with tight tolerances; its default stops at 0.2378 instead of 0.2408).
  For the densities, the authors' likelihood and least-squares
  cross-validation search locally from the rule of thumb, and their direct
  plug-in has no StatsPAI counterpart, so these criteria are translated to
  NumPy in [`hpfit.py`](hpfit.py). StatsPAI's
  `sp.kdensity(bw_method="lscv" | "lcv")` gives the same bandwidth in 13 of
  the 16 cases and another minimum of the criterion in 3; Stata has no such
  selector, so these bandwidths are not compared. Each bandwidth is
  computed once and handed to both StatsPAI and Stata.
- The wild bootstraps (Mammen's two-point multipliers, B = 399) are drawn
  once with NumPy; Stata loops over the same draws, so the bootstrap
  standard errors match exactly. R's draws cannot be reproduced: the
  bootstrap numbers differ from the book's by bootstrap noise.
- The authors' `kdensity()` divides by (n − 1)·h without leaving any
  observation out, so the book's densities are n/(n − 1) times the usual
  estimate computed here.

What the differences are:

- ⚠️ `ex5_2_ces`: the CES least-squares surface is flat along a ridge with
  δ → 1 (SSR 588.469 at δ = 1 − 2e-8, ρ = 16.47), so ρ is barely determined
  and `sp.nls`, which warns that it has not converged by R's criterion,
  stops slightly away from Stata. The sums of squares agree
  (`ex5_2_ces_ssr` ✅). Written as in the book, Stata's `nl` stops at a local
  minimum (ρ = −3.92, SSR 930.64); the do-file writes δ = 1 − exp(−q) and
  tries 16 starting values, which all reach 588.469.

**Not covered** (no StatsPAI function unless said otherwise; details in each script's header and
in the notes on StatsPAI):

- Chapters 3 (multivariate and conditional densities, R `np`), 6 (tests in
  regression), 7 (discrete densities), 11 (nonparametric panel estimators)
  and 12 (constrained regression) entirely.
- Chapter 4: all the tests (density equality, normality, independence,
  symmetry, Silverman's multimodality test).
- Chapters 5 and 8: the local-constant, local-linear and local-quadratic
  regressions in several regressors (Tables 5.4, 5.5, 5.7, 8.4), with their
  gradients, shares, returns to scale and bootstraps (`sp.lpoly` and
  `sp.lprobust` take one regressor); the CES shares (not ported).
- Chapter 9: the partially linear, single-index, additive and
  smooth-coefficient models and the specification tests (StatsPAI 1.62.0
  has `sp.semipar` and `sp.single_index`, not ported yet).
- Chapter 10: the nonparametric control-function IV.
- The triweight kernel: StatsPAI has it
  (`sp.kdensity(kernel="triweight")`), but Stata's `kdensity` does not, so
  there is no reference. The figures and histograms themselves.

## Data

```bash
pip install -r ../../requirements.txt
python anp_data.py     # downloads the data once into ~/.cache/anp-data
```

```python
from anp_data import read, names
df = read("hp.data")   # cross-country data of the applications in Chapters 2–9, 11–12
```

The authors serve the data and R code as Google Drive files on their
replication page, <https://www.the-smooth-operators.com/replication>.
[`anp_data.py`](anp_data.py) downloads the four data files into
`~/.cache/anp-data` (or `$ANP_CACHE`), 276 KB in all, and reads them as the
scripts' `read.csv(..., header=TRUE)` does. Drive files carry no version,
so nothing can be pinned. Chapter 1 also loads `age.income` from the R
package SemiPar (archived on CRAN); it comes from the CRAN mirror on
GitHub, pinned to SemiPar 1.0-4.2. `python anp_data.py` writes CSV copies
of all five to `<cache>/csv` for the do-files; the chapter scripts save the
bandwidths and bootstrap multipliers that Stata needs to `<cache>/derived`.

| Data set | Read by | Contents | Rows × cols |
|---|---|---|--:|
| `co2.emissions` | `chapter1.replicate.R` | Per-capita CO2 emissions by country, 1960 and 2005 | 152 × 2 |
| `anglin.gencay.1996` | `chapter1.replicate.R` | Anglin and Gençay (1996), Windsor house prices | 546 × 12 |
| `hp.data` | Chapters 2–9, 11, 12 | Cross-country output, labour, capital and schooling panel | 1,244 × 12 |
| `hp.data.chapter10` | `chapter10.replicate.R` | The same panel in another layout, with lagged capital and human capital | 1,127 × 14 |
| `age.income` | `chapter1.replicate.R` (`data(age.income)`, SemiPar) | Ullah (1985): age and log income of 205 Canadian workers | 205 × 2 |

## Original code

[`original/`](original/) holds the authors' R code from the replication
page, 25 files:

- `chapterN.replicate.R` (Chapters 1–12) reproduce each chapter's examples.
- `sourcecode/` holds the estimators they `source()`: `chapterN.code.R`,
  `bump.r` (modality tests, Chapter 4), `cons_lib.R` (constrained
  estimation, Chapter 12) and `table.R`.

The scripts read the data from a local `data/` folder. The authors allow
use of the code with a citation of the book.

## Gaps

None known: every file linked on the replication page is here.
