# Huber, *Causal Analysis* — in StatsPAI

Martin Huber, *Causal Analysis: Impact Evaluation and Causal Machine
Learning with Applications in R* (MIT Press, 2023). The R examples of
chapters 3–11 are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against the author's own Stata version of them, run in Stata 18, one number
at a time.

**Parity with Stata (StatsPAI 1.62.0): 43 of 48 results identical (two of them
with the book's R package instead of Stata), 4 close (⚠️), 1 within its search
accuracy (🎲).** Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python hca_data.py                          # downloads the data once
python ch04_selection_on_observables.py     # or open notebooks/ch04_selection_on_observables.ipynb
```

**Where the code comes from.** The author publishes his R examples (the
code the book prints), a Python translation and a Stata version on his page
at the University of Fribourg; `tools/fetch_original.py` saves them in
[`original/`](original/). They are a later version of the R examples PDF on
the MIT Press page. Examples are named after the author's numbering:
`ex4_13` is R example 13, in chapter 4.

**Where the data come from.** The examples load data sets shipped with R
packages. [`hca_data.py`](hca_data.py) downloads the CRAN source tarballs
of fixed versions, `https://cran.r-project.org/src/contrib/<pkg>_<version>.tar.gz`
(or `.../src/contrib/Archive/<pkg>/...` once superseded), and reads the data
files from them into `~/.cache/hca-data` (or `$HCA_CACHE`):

- `causalweight` 1.1.6: `JC`, `wexpect`, `coffeeleaflet`, `games`, `c401k`,
  `rkd`, `india` (the last two are the files the book reads from `C:/`);
- `Matching` 4.10-15 (`lalonde`), `COUNT` 1.3.5 (`lbw`), `datarium` 0.2.0
  (`marketing`), `localIV` 0.3.2 (`toydata`), `wooldridge` 1.4-7
  (`kielmc`), `did` 2.5.1 (`mpdta`), `rdrobust` 4.1.2
  (`rdrobust_RDsenate`), `RDHonest` 1.0.3 (`rcp`), `bunching` 0.8.6
  (`bunching_data`);
- `california_prop99.csv` from
  `https://raw.githubusercontent.com/synth-inference/synthdid/70c1ce3eac58e28c30b67435ca377bb48baa9b8a/data/california_prop99.csv`.

They equal the CSV files of the author's `data.zip`. `python hca_data.py`
also writes them as CSV to `~/.cache/hca-data/csv/`, where the do-files in
[`stata/`](stata/) read them. The book's bootstraps (examples 3, 11, 12,
18, 19, 35) draw their resamples once with NumPy; the scripts write them as
frequency weights to `~/.cache/hca-data/boot/`, and the do-files loop over
the same resamples, so the bootstrap standard errors can be compared.

## Chapters

| Ch. | Topic | R examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 3 | [Social experiments and linear regression](ch03_experiments_regression.py) | 1–6 | [ipynb](notebooks/ch03_experiments_regression.ipynb) | [do](stata/ch03.do) | 8/8 ✅ |
| 4 | [Selection on observables](ch04_selection_on_observables.py) | 7–24 | [ipynb](notebooks/ch04_selection_on_observables.ipynb) | [do](stata/ch04.do) | 16 ✅ · 4 ⚠️ |
| 5 | [Causal machine learning](ch05_causal_machine_learning.py) | 25–32 | [ipynb](notebooks/ch05_causal_machine_learning.ipynb) | — | not compared |
| 6 | [Instrumental variables](ch06_instrumental_variables.py) | 33–37 | [ipynb](notebooks/ch06_instrumental_variables.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [Difference-in-differences](ch07_difference_in_differences.py) | 38–41 | [ipynb](notebooks/ch07_difference_in_differences.ipynb) | [do](stata/ch07.do) | 4/4 ✅ |
| 8 | [Synthetic controls](ch08_synthetic_control.py) | 42–43 | [ipynb](notebooks/ch08_synthetic_control.ipynb) | [do](stata/ch08.do) | 2/2 ✅ |
| 9 | [Regression discontinuity, kink and bunching](ch09_regression_discontinuity.py) | 44–48 | [ipynb](notebooks/ch09_regression_discontinuity.ipynb) | [do](stata/ch09.do) | 4/4 ✅ |
| 10 | [Partial identification and sensitivity](ch10_partial_identification.py) | 49–51 | [ipynb](notebooks/ch10_partial_identification.ipynb) | [do](stata/ch10.do) | 4 ✅ · 1 🎲 |
| 11 | [Interference](ch11_interference.py) | 52 | [ipynb](notebooks/ch11_interference.ipynb) | — | not compared |

Chapters 1–2 have no code.

## R → StatsPAI → Stata

| Book (R) | StatsPAI | Stata reference |
|---|---|---|
| `lm`, `coeftest(..., vcovHC)` | `sp.regress(..., robust="hc3")` | `regress, vce(hc3)` |
| `boot(data, statistic, R)` | `sp.bootstrap(..., indices=)` | loop over the same resamples |
| `npreg(npregbw(...))` (np) | `sp.lpoly(..., degree=0, kernel="gaussian")`, `sp.npregress` bandwidth | `npregress kernel, estimator(constant)` |
| `Match(Y, Tr, X, M, BiasAdjust)` (Matching) | `sp.match(..., method="nnmatch", metric="ivariance")` | `teffects nnmatch` |
| `treatweight` (causalweight) | `sp.probit` score, `sp.ipw(..., propensity=)` | `probit`, weighted means |
| `CBPS` | `sp.cbps(..., variant="over", weighting_point="mle")` | `psweight cbpsoid` |
| `drgee` | `sp.g_estimation(..., propensity_model="logit")` | `drglm` |
| `matchit(..., replace = FALSE)` | `sp.psmatch2(..., replace=False)`, `.pstest()` | `psmatch2, noreplacement`, `pstest` |
| `ci.qte` (qte) | `sp.qte(..., method="firpo_qte")` | `ivqte` |
| `treatDML`, `causal_forest`, `policy_tree` | `sp.dml(model="irm")`, `sp.causal_forest`, `sp.policy_tree` | — |
| `ivreg` (AER) | `sp.ivreg(..., robust="hc3")` | `ivregress 2sls`, HC3 in Mata |
| `lateweight` | `sp.probit` score of $Z$, two `sp.ipw` | `probit`, weighted means |
| `att_gt`, `aggte` (did) | `sp.callaway_santanna(..., estimator="dr")`, `sp.aggte(type="group")` | `csdid`, `estat group` |
| `CiC` (qte) | `sp.cic(...)` | `cic continuous` |
| `synthdid_estimate` | `sp.sdid(..., method="sdid" / "sc")` | `sdid` |
| `rdrobust`, `rdplot` | `sp.rdrobust(...)`, `sp.rdplot(...)` | `rdrobust`, `rdplot` |
| `DCdensity` (rdd) | `sp.mccrary_test`; `sp.rddensity` | `rddensity` |
| `bunchit` (bunching) | `sp.bunching(...)` | — |
| `ATEbounds` (experiment) | `sp.attrition_bounds(..., method="manski")` | means |
| `leebounds` | `sp.lee_bounds(..., trimming="leebounds")` | `leebounds` |
| `hlsens` (rbounds) | `sp.rosenbaum_bounds(..., estimates=True)` | `rbounds` |
| `estimates_hierarchical` (interference) | `sp.two_stage_interference(...)` | — |

## Where Stata and R differ

In four examples the author's Stata command does not compute what the R
code of the book does.

- `ex3_5_bw`: Stata's `npregress` stops its cross-validation at a bandwidth
  of 18.315; the minimiser of the criterion is 20.162, in StatsPAI and in
  R's `np::npregbw`. It is compared with R ([`r/ch03.R`](r/ch03.R)). At the
  same bandwidth the curves are identical (`ex3_5_fit`).
- `ex4_13`: the over-identified CBPS. StatsPAI's default agrees with R
  `CBPS` (−332.04); Stata's `psweight cbpsoid` fixes the weighting matrix at
  the logit estimates and gives −337.93, which
  `sp.cbps(weighting_point="mle")` reproduces.
- `ex4_21`: Firpo's quantile treatment effects. `ivqte`'s weights are the
  inverse probability weights plus a constant, which
  `sp.qte(parity="stata")` reproduces.
- `ex7_41`: changes-in-changes. Stata's `cic` builds the counterfactual
  distribution function, StatsPAI and R's `qte` map each observation
  (Athey and Imbens' sample estimator). In a finite sample the two differ:
  the mean is 1342.02 against 957.35, and 2 of the 19 quantile effects
  change. It is compared with R ([`r/ch07.R`](r/ch07.R)).

The four ⚠️ come from a few of the 999 shared bootstrap resamples, and
differ by less than 0.2%. In `ex4_12`, `ex4_18` and `ex4_19` a covariate
predicts smoking perfectly in some resamples: Stata's `probit` drops it,
StatsPAI (like R's `glm`) keeps it. In `ex4_11_p` (the p-value of the
bootstrapped matching estimate) two controls are within 1e-9 of the same
distance in 16 resamples: `sp.match` counts them as tied (as R's `Match`
does), `teffects nnmatch` does not. The 🎲 is a Hodges–Lehmann estimate of zero that `rbounds` finds
to 1e-6 (−4.3e−7).

## Not covered

- Example 5's gradient (`npreg(..., gradients = TRUE)`): `sp.lpoly` gives
  no derivative, and `sp.lprobust(deriv=1)` is the slope of a local
  polynomial of order ≥ 1, not the local-constant gradient.
- Example 20: `sp.dose_response(method="dr")` refuses the book's data
  (shown in the script); Stata has no counterpart of `npcausal::ctseff`.
- Examples 22–24: `dyntreatDML` and `medDML` (double machine learning for
  dynamic treatments and for mediation with several mediators).
- Example 39: `didweight` (IPW difference-in-differences with covariates,
  one probit score per comparison cell). StatsPAI 1.48.0's
  `sp.drdid(est_method="ipw")` is a different IPW estimator (one score of
  the treatment group), and the author gives no Stata code.
- Chapter 5, examples 36–37, 45 (`DCdensity`), 48 and 52 are run but not
  compared: random learners and sample splits, or no Stata counterpart.
- `ATEbounds`' Bonferroni confidence intervals (example 49).

## Where the code needed care

| Book | StatsPAI / Stata | Why |
|---|---|---|
| `ivqte Y year i.action userscore (D)` (author's Stata) | `ivqte Y (D), continuous(year userscore) dummy(action)` | the author's syntax asks for conditional QTEs and stops |
| `teffects ipw` (author's Stata, example 12) | trimmed probit IPW by hand | `treatweight` drops scores outside [0.05, 0.95] |
| `predict ps, pr` | `predict double ps, pr` | scores stored as floats change the matches in 69 of 999 resamples |
| `gen D = (retired=="TRUE")` | `gen D = retired` | `hca_data.py` writes the logical column as 0/1 |
| `multi_arm_causal_forest` scores | `scores=gamma.ravel()` | `get_scores()` is (n, 1) for a binary treatment |
| `india` with `na.omit` | drop 4 villages left with one arm | `sp.two_stage_interference` needs both arms in each group |
