# Gertler et al., *Impact Evaluation in Practice* — in StatsPAI

<img src="cover.jpg" alt="Cover of Impact Evaluation in Practice" width="180" align="right">

Paul J. Gertler, Sebastian Martinez, Patrick Premand, Laura B. Rawlings and
Christel M. J. Vermeersch, *Impact Evaluation in Practice* (2nd ed.,
Inter-American Development Bank and World Bank, 2016). Book page:
<https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice>

The book's running case, the Health Insurance Subsidy Program (HISP), is
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
the World Bank's do-file (Examples 1–16 of the technical companion) and
Lukas F. Beiser-McGrath's R walk-through, which adds the book's tables
the do-file skips. Every result is checked against Stata 18.

**Parity with Stata: all 60 results identical (60 ✅, 0 ⚠️, 0 ❌).** Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-gertler-impact-evaluation-practice-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-gertler-impact-evaluation-practice-done.md).

## Run it

```bash
pip install statspai jupytext
python iep_data.py                      # downloads the data once, writes the random draws
python ch08_matching.py                 # or open notebooks/ch08_matching.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata`, then
`stata-mp -b do ch08.do`); they need `python iep_data.py` first, and
`psmatch2` (with `pstest`), `rddensity` and `rdrobust` from SSC.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Causal inference and counterfactuals: before–after, enrolled vs not](ch03_counterfactuals.py) | [ipynb](notebooks/ch03_counterfactuals.ipynb) | [do](stata/ch03.do) | 4/4 ✅ |
| 4 | [Randomized assignment: balance, ITT](ch04_randomized_assignment.py) | [ipynb](notebooks/ch04_randomized_assignment.ipynb) | [do](stata/ch04.do) | 16/16 ✅ |
| 5 | [Instrumental variables: ITT, LATE, randomized promotion](ch05_instrumental_variables.py) | [ipynb](notebooks/ch05_instrumental_variables.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | [Regression discontinuity design](ch06_regression_discontinuity.py) | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 6/6 ✅ |
| 7 | [Difference-in-differences](ch07_difference_in_differences.py) | [ipynb](notebooks/ch07_difference_in_differences.ipynb) | [do](stata/ch07.do) | 6/6 ✅ |
| 8 | [Matching: `psmatch2`, `pstest`, matched DiD, `MatchIt`](ch08_matching.py) | [ipynb](notebooks/ch08_matching.ipynb) | [do](stata/ch08.do) | 13/13 ✅ |
| 15 | [Choosing a sample: power calculations](ch15_sample_size.py) | [ipynb](notebooks/ch15_sample_size.ipynb) | [do](stata/ch15.do) | 6/6 ✅ |

Chapters 1–2, 9–14 and 16–17 have no HISP computations and are not
covered.

## How the comparison was set up

- **Standard errors.** The do-file clusters by village (CR1, Stata
  `cl()`); the R walk-through uses `estimatr`, whose defaults are HC2 and,
  with clusters, CR2. The R versions are run with `robust="hc2"` and
  `cluster=..., vce="cr2"` and checked against Stata 18's
  `vce(hc2)` and `vce(hc2 clustvar)`.
- **2SLS.** `sp.ivreg` divides the residual variance by N − K, as the
  do-file's old `ivreg` does; the reference is `ivregress 2sls, small`.
  The R walk-through's `iv_robust(..., clusters=)` (CR2 for IV) is run
  with `sp.ivreg(..., vce="cr2")` and matches `estimatr` (−9.49977,
  se 1.142234), but Stata has no CR2 for IV, so it is not counted.
- **Matching.** Nearest-neighbour matching is decided by the eighth digit
  of the propensity score. The do-file lets `psmatch2` fit the probit with
  Stata's default tolerances, which stops 1e-7 short of the maximum and
  flips two matches (ATT −9.969). The reference fits the probit to
  convergence and passes the score to `psmatch2, pscore()` (ATT −9.955,
  equal to StatsPAI's). The random sort order and the 50 bootstrap
  resamples of the do-file are drawn in NumPy with fixed seeds
  ([`iepfit.py`](iepfit.py)); `python iep_data.py` writes them to CSV for
  Stata. `pstest` is compared through `result.pstest()`; the household
  without baseline covariates is dropped before matching, because
  `pstest()` fails on a frame that keeps it (the matches do not change).
- **`MatchIt`.** R's greedy 1:1 matching without replacement (largest
  score first, nearest unused control, ties by row order) is reproduced
  with `sp.match(..., replace=False, m_order="largest", ties="first")`
  and written out in Mata in the Stata run. On converged probits the
  matched effects are −11.095 and −9.990; the R walk-through prints
  −11.156 and −10.001, because R's `glm` stops about 1e-6 from the
  maximum and `MatchIt` breaks ties its own way: 5 (full model) and 197 (limited
  model) of the 5,928 matched households differ.
- **Frequency weights.** `reg ... [fweight=_weight]` is run by repeating
  each row `_weight` times (StatsPAI 1.47.0 has no frequency weights in
  `sp.regress`; the next release adds `weights_as="frequency"`).
- **Fixed effects.** `sp.panel(..., time="round")` fails when `round` is
  also a regressor (fixed on StatsPAI's main branch); a copy named
  `period` is the time index.
- **Power.** `sp.power_ttest` gives the t-test sample sizes of
  `power twomeans` (R `pwr.t.test`). StatsPAI cannot solve for the
  per-group size of the do-file's `sampsi` or for the cluster size of a
  cluster-randomized design; those are found by solving `sp.power_rct`
  and `sp.power_cluster_rct` for 80% power with SciPy and compared with
  `power twomeans, knownsds` / `cluster` (`nfractional`). `iclassr` and
  `sampclus` (STB) are replaced by `loneway` and `power twomeans, cluster`.

## Not covered

- Figures: kernel densities of the propensity score, the RDD scatter
  and density plots, the do-file's `graph7`.
- The binomial tests that `rddensity` prints beside the density test:
  `sp.rddensity` picks other windows than Stata and R (see the notes on
  StatsPAI); the density test itself is compared.
- `psmatch2, noreplacement`: `sp.psmatch2(replace=False)` follows another
  matching rule (−9.914 against Stata's −9.878); not in the book's code.
- The R walk-through's IV with CR2 errors is checked against R only; its
  `fishmethods::clus.rho` and `clusterPower::crtpwr.2mean` are not run,
  and its 40.5 clusters per arm is left out (Stata takes whole clusters).
- Randomization inference (not in the book or its code).

## Data

```bash
pip install -r ../../requirements.txt
python iep_data.py      # downloads the data once into ~/.cache/iep-data
```

```python
from iep_data import read
df = read("evaluation")
```

The book's applied case is the Health Insurance Subsidy Program (HISP), a
fictional program evaluated with simulated household data. The World Bank
published the data and its do-file on the book's page (`HISP.zip`,
`Technical-Companion.zip`); those links are now dead.
[`iep_data.py`](iep_data.py) takes `evaluation.dta`, and a table of its
variables, from Lukas F. Beiser-McGrath's R version of the case
([lfbeisermcgrath/rimpactevaluation](https://github.com/lfbeisermcgrath/rimpactevaluation),
fixed commit `e6491a1`) into `~/.cache/iep-data` (or `$IEP_CACHE`). That
`evaluation.dta` is byte-identical (same SHA-256) to the one in the Wayback
Machine's copy of the World Bank's `Technical-Companion.zip` (7 February 2017).
Run as a script, `iep_data.py` also writes the random draws of chapter 8
(`csv/match_u.csv`, `csv/boot.csv`) for the Stata reference run.

| Data set | Contents | Rows × cols |
|---|---|---|
| `evaluation` | HISP households by survey round (baseline and follow-up) | 19,827 × 22 |
| `variable_desc` | names and descriptions of the 22 variables | 22 × 2 |

## Original code

[`original/`](original/), 9 files:

- `stata/3. IEP Technical Companion Do File.do`: the World Bank's do-file for
  the HISP examples (September 2016), from the Wayback Machine's copy of
  `Technical-Companion.zip`;
- `r/`: the R code of Beiser-McGrath's
  [R walk-through of the case](https://lfbeisermcgrath.github.io/rimpactevaluation/),
  one file per web chapter: randomized assignment, instrumental variables,
  regression discontinuity, difference-in-differences, matching, design and
  sampling.

## Gaps

- `HISP.zip`, the other archive once linked from the book's page, could not
  be fetched (its Wayback copy was rate-limited when this folder was set
  up). The Technical Companion already holds the do-file and the data.
- The do-file installs `psmatch2` from SSC and three packages from the
  Stata Journal and STB archives (`st0366`, `sg65`, `sxd4`); the reference
  runs use `psmatch2`, and Stata 18's built-in `loneway` and `power` in
  place of `sg65` (`iclassr`) and `sxd4` (`sampclus`).
