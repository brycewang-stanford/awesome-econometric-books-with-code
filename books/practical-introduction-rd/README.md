# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression Discontinuity Designs* — in StatsPAI

<img src="cover-extensions.jpg" alt="Cover of A Practical Introduction to Regression Discontinuity Designs, Extensions" width="140" align="right">
<img src="cover.jpg" alt="Cover of A Practical Introduction to Regression Discontinuity Designs: Foundations" width="140" align="right">

Matias D. Cattaneo, Nicolás Idrobo and Rocío Titiunik, *A Practical
Introduction to Regression Discontinuity Designs*, Cambridge Elements:
[*Foundations*](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2020_CUP.pdf)
(2020) and
[*Extensions*](https://rdpackages.github.io/references/Cattaneo-Idrobo-Titiunik_2024_CUP.pdf)
(2024). Every code snippet, table and figure of the authors' replication
code is re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity (StatsPAI 1.64.0): 309 of 365 examples identical, the other 56 agree within
Monte Carlo error.** Each `rdrobust` example compares 8 numbers:
the conventional and bias-corrected estimates, their standard errors, the
bandwidths `h` and `b` on each side, and the effective N on each side. The
scripts call `sp.rdrobust`, `sp.rdbwselect`, `sp.rdmc` and `sp.rdms` with
`rdrobust_version="4.1.1"`, the numerical conventions of rdrobust 11.1.1,
the Stata reference run (StatsPAI's default, `"4.0.0"`, selects bandwidths
that differ in the fifth digit). The full report is
[`parity/PARITY.md`](parity/PARITY.md).

**The two-sided randomization p-value.** rdlocrand defines it as
P(|T\*| ≥ |T|); its R package computes that, and so does StatsPAI by default.
Its Stata version reads the p-value from `permute`, which since Stata 16 returns
2·min(one-sided p). For binary covariates the two differ by more than Monte
Carlo error. The scripts pass `pvalue="doubled"` (new in StatsPAI 1.63.0) to
use Stata's rule. One number is compared with R, not Stata: the recommended
window of Extensions Snippet 11. It is 0.130 in the book, R and StatsPAI, and
0.240 in this Stata run because of one random draw; with twelve other seeds
Stata gives 0.130 too. The R scripts and their numbers, under R's own rule,
are in [`r/`](r/) and `parity/r_results/`.

**🎲 Monte Carlo numbers.** `rdrandinf` and `rdwinselect` compute
permutation p-values from 1,000 random re-assignments of treatment, and the
Fisherian confidence intervals invert those tests over a grid. Stata, R and
NumPy draw different random numbers, so these cannot be identical. They are
marked 🎲 when they agree within three Monte Carlo standard errors (CI end
points: within three grid steps), and ❌ otherwise. The standard error is that
of twice a one-sided proportion, sqrt(p(2 − p)/R). Everything else is
deterministic and compared exactly: observed statistics, large-sample
p-values, window counts, binomial tests, and window selection with `approx`.

**Speed.** The whole book runs in about 10 seconds with StatsPAI. Stata
takes about 3.3 minutes; the two Fisherian confidence intervals of
Extensions §2 alone take a minute each, against well under a second in
StatsPAI.

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python cit_data.py                       # downloads the 8 datasets once (about 11 MB)
python ch04_continuity_based_approach.py # or open notebooks/ch04_continuity_based_approach.ipynb
```

[`cit_data.py`](cit_data.py) downloads the authors' `.dta` files from their
GitHub repositories,
[CIT_2020_CUP](https://github.com/rdpackages-replication/CIT_2020_CUP) and
[CIT_2024_CUP](https://github.com/rdpackages-replication/CIT_2024_CUP), and
caches them in `~/.cache/cit-data` (or `$CIT_CACHE`). The Stata do-files
read the same cache. They need `rdrobust` 11.1.1, `rddensity` 3.0,
`rdlocrand` 3.0 and `rdmulti`:

```stata
net install rdrobust,  from(https://raw.githubusercontent.com/rdpackages/rdrobust/master/stata) replace
net install rddensity, from(https://raw.githubusercontent.com/rdpackages/rddensity/master/stata) replace
net install lpdensity, from(https://raw.githubusercontent.com/nppackages/lpdensity/master/stata) replace
net install rdlocrand, from(https://raw.githubusercontent.com/rdpackages/rdlocrand/master/stata) replace
net install rdmulti,   from(https://raw.githubusercontent.com/rdpackages/rdmulti/master/stata) replace
```

The chapter files follow the two volumes. *Foundations* Section *k* is
`ch0k`. *Extensions* Section *k* is `ch1k`. `ch06` re-runs the whole of
*Foundations* on the authors' second dataset (the U.S. Senate). In the
parity ids, `ex<ch>_<n>` is code snippet *n* and `sec<ch>_<n>_tab|fig` is
Table or Figure *n*.

## Chapters

| File | Topic | Data | Snippets, tables and figures | Notebook | Stata | Parity |
|---|---|---|---|---|---|:-:|
| [ch02](ch02_sharp_rd_design.py) | *Foundations* §2: the sharp RD design | Meyersson (2014) | Figure 3, Table 1 | [ipynb](notebooks/ch02_sharp_rd_design.ipynb) | [do](stata/ch02.do) | 3/3 ✅ |
| [ch03](ch03_rd_plots.py) | §3: RD plots | Meyersson | Snippets 1–7, Table 2, Figures 5–11 | [ipynb](notebooks/ch03_rd_plots.ipynb) | [do](stata/ch03.do) | 8/8 ✅ |
| [ch04](ch04_continuity_based_approach.py) | §4: the continuity-based approach | Meyersson | Snippets 8–28, Figure 15 | [ipynb](notebooks/ch04_continuity_based_approach.ipynb) | [do](stata/ch04.do) | 23/23 ✅ |
| [ch05](ch05_validation_falsification.py) | §5: validation and falsification | Meyersson | Snippets 29–34, Tables 4–6, Figures 16–22 | [ipynb](notebooks/ch05_validation_falsification.ipynb) | [do](stata/ch05.do) | 51/51 ✅ |
| [ch06](ch06_senate_application.py) | §2–§5 on the Senate data | Cattaneo, Frandsen, Titiunik (2015) | the same snippets and tables | [ipynb](notebooks/ch06_senate_application.ipynb) | [do](stata/ch06.do) | 95/95 ✅ |
| [ch12](ch12_local_randomization.py) | *Extensions* §2: local randomization | Senate | Snippets 1–7, Tables 2–3, Figures 4, 6 | [ipynb](notebooks/ch12_local_randomization.ipynb) | [do](stata/ch12.do) | 37 ✅ · 21 🎲 |
| [ch13](ch13_fuzzy_rd.py) | §3: the fuzzy RD design | Ser Pilo Paga | Snippets 8–17, Tables 4–5, Figures 8–9 | [ipynb](notebooks/ch13_fuzzy_rd.ipynb) | [do](stata/ch13.do) | 31 ✅ · 18 🎲 |
| [ch14](ch14_discrete_running_variable.py) | §4: discrete running variables | Lindo, Sanders, Oreopoulos (2010) | Snippets 18–27, Tables 6–8, Figures 10–11 | [ipynb](notebooks/ch14_discrete_running_variable.ipynb) | [do](stata/ch14.do) | 36 ✅ · 17 🎲 |
| [ch15](ch15_multi_cutoff.py) | §5: multiple cutoffs | Ser Pilo Paga | Snippets 28–32, Figure 15 | [ipynb](notebooks/ch15_multi_cutoff.ipynb) | [do](stata/ch15.do) | 17/17 ✅ |
| [ch16](ch16_multi_score.py) | §5: multiple scores, geographic RD | Ser Pilo Paga; Keele and Titiunik (2015) | Snippets 33–41, Table 11, Figures 17–18 | [ipynb](notebooks/ch16_multi_score.ipynb) | [do](stata/ch16.do) | 8/8 ✅ |

Not covered: the histograms of Figures 10 and 19 are drawn but not compared,
and the hand-drawn `twoway` version of Figure 15b is replaced by
`sp.rdmcplot`.

## The Stata reference run and the book

The reference run uses the current releases of the authors' packages:
rdrobust 11.1.1, rddensity 3.0, rdlocrand 3.0 and rdmulti. The monographs
were written with the 2020 releases, so some numbers differ from the printed
ones. Where the book used them, Stata and StatsPAI make the same changes:

- **Clustered standard errors (Foundations Snippets 27–28).** rdrobust 11
  dropped `vce(nncluster)` and runs it as `vce(cr1)`. `sp.rdrobust(cluster=...)`
  gives the same CR1 variance.
- **The selected window of Extensions §3.** The authors chose 0.13000107 from
  randomization p-values. This run's Stata `rdwinselect` recommends 0.240 (a
  Monte Carlo result; other seeds give 0.130). The analysis keeps the authors' 0.13000107, as their
  code does.
- **The book's note on `masspoints(off) stdvars(on)`** for replicating the
  monograph with newer rdrobust is not used here. Both programs run with
  the current defaults.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `rdplot ..., genvars` / `e(J_star_l)` | `fig, ax = sp.rdplot(...)`; `fig.rdplot_data` | The numbers ride on the figure: `J`, `J_IMSE`, `J_MV`, `coef`, `vars_bins` |
| `rdrobust` (rdrobust 11.1.1) | `sp.rdrobust(..., rdrobust_version="4.1.1")` | StatsPAI's default bandwidth conventions are rdrobust 4.0.0's (no padding of the pilot bandwidth) |
| `rdplot ..., support(-100 100)` | `sp.rdplot(..., support=(-100, 100))` | Without it the bins cover only the observed range |
| `e(tau_cl)`, `e(tau_bc)`, `e(se_tau_rb)` | `model_info["conventional"]`, `model_info["robust"]` | The headline `estimate` of an `sp.rdrobust` result is the *bias-corrected* one, while Stata's table shows the conventional estimate |
| `rdmc`'s `e(b)` | `cutoff_results[j]["estimate_robust"]` | `e(b)` holds the bias-corrected estimates; `e(coefs)` and StatsPAI's `estimate` the conventional ones |
| `rdms ..., xnorm(x)` (4th column) | `m.pooled_estimate`, `m.pooled_se`; bandwidth and N from `sp.rdrobust(df, y, x="xnorm")` | `sp.rdms` returns the pooled estimate but not its bandwidth or effective N |
| `rdwinselect` `r(results)`, window | `window_right - c` | StatsPAI gives the window end on the score's scale; Stata gives its length from the cutoff |
| `gen aux1 = abs(running_sisben)` | `.astype("float32")` | The authors' helper variables are floats; the perpendicular distance inherits their rounding |
| `running_saber11^2` | `read_data` returns float64 | The score is stored as `int16`; squaring it in NumPy overflows (Stata computes in double) |
| `rdrandinf, fuzzy(D tsls)` | `sp.rdrandinf(..., fuzzy="D", fuzzy_stat="tsls", vce="hc0")` | Stata's 2SLS standard error is HC0 (`ivregress, robust`); StatsPAI's default is HC1, as R's rdlocrand |
