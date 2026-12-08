# Blair, Coppock and Humphreys, *Research Design in the Social Sciences* — in StatsPAI

<img src="cover.jpg" alt="Cover of Research Design in the Social Sciences" width="180" align="right">

Graeme Blair, Alexander Coppock and Macartan Humphreys, *Research Design in
the Social Sciences: Declaration, Diagnosis, and Redesign* (Princeton
University Press, 2023). Free online: <https://book.declaredesign.org/>.
The book's design declarations (R, DeclareDesign) are simulated in Python,
estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI),
diagnosed, and checked against Stata 18 on the same simulated data sets.

**Parity with Stata: 157 of 157 results identical** (single estimates and
diagnoses from 100–500 simulated data sets each; nothing within 1e-2 only, nothing differs). Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-blair-coppock-humphreys-research-design-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-blair-coppock-humphreys-research-design-done.md).

## Run it

```bash
pip install statspai jupytext
python ch10_diagnosing.py      # or open notebooks/ch10_diagnosing.ipynb
```

**How the simulations work.** A DeclareDesign declaration states a model,
an inquiry, a data strategy (sampling, assignment, measurement) and an
answer strategy (an estimator); `diagnose_design()` simulates it many times
and reports bias, RMSE, power, coverage, the mean standard error and the
mean estimate. R's random numbers cannot be reproduced in Python, so
[`rdss_sim.py`](rdss_sim.py) re-implements each declaration's data step
with NumPy, together with the randomizr / fabricatr functions they use
(`complete_ra`, `block_ra`, `cluster_ra`, `block_and_cluster_ra`,
`strata_rs`, `cluster_rs`, ...). Each design is simulated once, with a seed
fixed by its name, and written to `~/.cache/rdss-data/sim/<design>.csv`
(or `$RDSS_CACHE/sim`). The chapter script estimates every simulated data
set with StatsPAI and averages the diagnosands ([`rdfit.py`](rdfit.py));
the do-files in [`stata/`](stata/) read the same CSV files and run the
Stata estimator on each (`pdiag.ado`). So the two sides see identical
data, and a diagnosand agrees exactly when every one of the hundreds of
estimates, standard errors, p-values and intervals behind it agrees. The
numbers differ from the book's printed diagnoses by Monte Carlo error only
(500 simulations by default; 100 or 200 for the larger designs, stated in
each chapter).

**Run order.** Each chapter script writes the simulated data its do-file
reads; Chapters 9 and 21 also write CSV copies of the real data
(`clingingsmith_etal`, `foos_etal`, `bonilla_tillery`) to
`~/.cache/rdss-data/csv`. Run the chapter script before its do-file.

Estimator conventions kept from estimatr (and matched in Stata):

- `lm_robust` is OLS with HC2 standard errors (`sp.regress(..., vce="hc2")`,
  Stata `vce(hc2)`); with clusters it is CR2 with Bell–McCaffrey degrees of
  freedom (`vce="CR2", dfadjust=True`; Stata `vce(hc2 clustvar, dfadjust)`);
  `se_type = "stata"` is CR1 (`cluster=`; `vce(cluster)`).
- `difference_in_means` is Neyman's estimator with Welch–Satterthwaite
  degrees of freedom (`sp.difference_in_means`; book-local `dimwelch.ado`),
  block-size weights and N − 2 × blocks df when blocked (`dimblock.ado`).
- `iv_robust` is 2SLS with HC2 computed from the second-stage leverages
  (`sp.ivreg(..., vce="hc2")`; book-local `ivhc2.ado`).
- A standard error of exactly 0 (an outcome with no variation, Declaration
  5.1) gets p = 0 and a zero-width interval, as estimatr reports it; Stata
  leaves them missing, so `pdiag.ado` fills them in.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [What is a research design?](ch02_what_is_a_design.py) | [ipynb](notebooks/ch02_what_is_a_design.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 4 | [Getting started](ch04_getting_started.py) | [ipynb](notebooks/ch04_getting_started.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 5 | [Declaring designs](ch05_declaring.py) | [ipynb](notebooks/ch05_declaring.ipynb) | [do](stata/ch05.do) | 2/2 ✅ |
| 7 | [Defining the inquiry](ch07_inquiry.py) | [ipynb](notebooks/ch07_inquiry.ipynb) | [do](stata/ch07.do) | 1/1 ✅ |
| 9 | [Choosing an answer strategy](ch09_answer_strategy.py) | [ipynb](notebooks/ch09_answer_strategy.ipynb) | [do](stata/ch09.do) | 23/23 ✅ |
| 10 | [Diagnosing designs](ch10_diagnosing.py) | [ipynb](notebooks/ch10_diagnosing.ipynb) | [do](stata/ch10.do) | 13/13 ✅ |
| 11 | [Redesigning](ch11_redesign.py) | [ipynb](notebooks/ch11_redesign.ipynb) | [do](stata/ch11.do) | 12/12 ✅ |
| 12 | [Design example (a cluster-randomized trial in Italian villages)](ch12_villages.py) | [ipynb](notebooks/ch12_villages.ipynb) | [do](stata/ch12.do) | 3/3 ✅ |
| 13 | [Designing in code](ch13_planning.py) | [ipynb](notebooks/ch13_planning.ipynb) | [do](stata/ch13.do) | 3/3 ✅ |
| 15 | [Observational designs for descriptive inference](ch15_sampling.py) | [ipynb](notebooks/ch15_sampling.ipynb) | [do](stata/ch15.do) | 15/15 ✅ |
| 16 | [Observational designs for causal inference](ch16_observational.py) | [ipynb](notebooks/ch16_observational.ipynb) | [do](stata/ch16.do) | 14/14 ✅ |
| 17 | [Experimental designs for descriptive inference](ch17_measurement.py) | [ipynb](notebooks/ch17_measurement.ipynb) | [do](stata/ch17.do) | 16/16 ✅ |
| 18 | [Experimental designs for causal inference](ch18_experimental.py) | [ipynb](notebooks/ch18_experimental.ipynb) | [do](stata/ch18.do) | 32/32 ✅ |
| 19 | [Complex designs (meta-analysis and coordinated trials)](ch19_complex.py) | [ipynb](notebooks/ch19_complex.ipynb) | [do](stata/ch19.do) | 9/9 ✅ |
| 21 | [Planning (the Bonilla and Tillery 2020 preanalysis plan)](ch21_preanalysis.py) | [ipynb](notebooks/ch21_preanalysis.ipynb) | [do](stata/ch21.do) | 1/1 ✅ |
| 23 | [Integration (is the design robust to the model?)](ch23_integrity.py) | [ipynb](notebooks/ch23_integrity.ipynb) | [do](stata/ch23.do) | 7/7 ✅ |

## Differences from the book, and what differs between StatsPAI and Stata

Every compared result agrees with Stata (see the parity line above). What
had to be done for that, and where the port departs from the book:

- **Simulated, not R, random numbers.** Diagnosands differ from the book's
  printed diagnoses by Monte Carlo error; the number of simulations is 500
  (100 or 200 for the larger designs: 4.1 as in the book, 10a, 11.3, 11.4,
  12.1, 15.3–15.5, 16.5–16.6, 17.2, 17.5).
- **Redesign grids** are diagnosed on a subset or a single value: 9.4 all
  ten means; 10a all 21 designs (`ex10_5_*`); 11.3 N ∈ {100, 500, 1000} ×
  probability ∈ {0.1, 0.3, 0.5}; 15.3 half the localities; 16.6 bandwidth
  0.25; 17.4 N = 1,000 with 10% hiding; 18.11 100 units, effect 0.35.
- **11.1:** R's `prop.test` applies a continuity correction; `sp.prtest`
  (1.47.0) and Stata's `prtest` do not, so the uncorrected test is compared.
- **11.5:** logit and probit diagnoses use only the simulations in which
  neither arm is all 0 or all 1 (with N = 10, separation is common and R,
  Stata and StatsPAI treat it differently). When the two arms have the same
  share, Stata's `margins` reports the marginal effect as "(omitted)" with
  no standard error; the do-file computes the same delta-method average
  marginal effect with `nlcom` (`amez.ado`), which matches `sp.margins`.
- **15.4:** Stata's Laplace `melogit` stops with "convergence not achieved"
  in 13 of the 100 data sets; refitted with `technique(bfgs)` it reaches the
  log likelihood StatsPAI reports.
- **17.1:** the book's code compares "Never-Responder" with the value
  "Never-responder" (case), so in the printed code everyone responds; this
  port implements the intended design.
- **18.4:** `sp.lm_lin` has no `weights`, so the weighted Lin estimator is
  written out with `sp.regress` (in this design weighted and unweighted
  centring coincide).
- **18.10:** with a dummy per unit and clusters by unit, Stata 18's
  `vce(hc2 units, dfadjust)` declares the variance matrix singular and
  leaves every standard error missing; only the coefficient and the bias,
  RMSE and mean estimate are compared. StatsPAI's full diagnosis
  (`diag18_10`) is shown in the notebook but not checked.
- **19.3:** metafor's fixed-effects model has no τ² (reported 0);
  `sp.meta_analysis(method="fixed")` still reports a heterogeneity estimate
  in `.tau2`, which the script replaces by 0.
- **9.7:** the observed estimate (2.8 points, as in the book) is compared
  on coefficient and CR2 standard error. With weights StatsPAI cannot give
  Bell–McCaffrey degrees of freedom (`dfadjust=True` refuses `weights=`),
  so its p-value uses G − 1 = 612 df (0.1238 against Stata's 0.125).
- The randomization-inference p-value of 9.7 and the bootstrap of 9.5 use
  the same 500 assignments / resamples on both sides, so they are compared
  exactly, not within Monte Carlo error.

## Not covered

- **9.3** Bayesian estimate of a mean with `rstanarm::stan_glm` (Gaussian
  family with a log link and a normal prior): StatsPAI's Bayesian
  regressions have no such model, and MCMC draws are not comparable.
- **16.1** Process tracing with `CausalQueries` (Bayesian causal models): no
  counterpart in StatsPAI or Stata.
- **18.13** Aronow–Samii estimator of spillovers on the Fairfax County
  precinct map (`fairfax` is an R `sf` object; no estimator in StatsPAI or
  Stata).
- **19.1** Subgroups found by a causal forest (`grf`): the forest is random
  and implementation-specific, so the subgroups, and the OLS estimates in
  them, cannot be matched.
- **19.2** A structural model fitted with `bbmle::mle2` and a hand-written
  likelihood: StatsPAI has no general user-likelihood optimiser.
- **13.1, 18.1** are the same design as 10.1 (two arms, N = 100, effect
  0.2, OLS with HC2); see `ex10_1_diag`. **17.6b** (the trust game with
  deception) is not ported; 17.6a is.
- Chapters 3, 6, 8, 14, 20 and 22 have no numbered declaration and no
  estimate to reproduce. The redesign grids are diagnosed on a subset of
  their parameter values (stated in each chapter); the figures are not
  reproduced.

## Data

```bash
pip install -r ../../requirements.txt
python rdss_data.py      # downloads the data once into ~/.cache/rdss-data
```

```python
from rdss_data import read
df = read("lapop_brazil")
```

The data are in the book's companion R package
[rdss](https://cran.r-project.org/package=rdss). [`rdss_data.py`](rdss_data.py)
downloads its `data/*.rda` files from the CRAN mirror on GitHub, pinned to
version 1.0.16, and reads them with `rdata` (no R needed). Total download:
about 1.4 MB.

| Data set | Contents | Rows × cols |
|---|---|---|
| `bonilla_tillery` | Replication data for Bonilla and Tillery (2020), *APSR* | 849 × 10 |
| `clingingsmith_etal` | Replication data for Clingingsmith, Khwaja and Kremer (2009), *QJE* | 958 × 8 |
| `fairfax` | Voting precincts of Fairfax County, Virginia (R `sf` object) | 238 × 10 |
| `foos_etal` | Replication data for Foos, John, Müller and Cunningham (2021), *JOP* | 8,375 × 5 |
| `la_voter_file` | Voter file sample for Los Angeles County | 1,000 × 4 |
| `lapop_brazil` | Teaching data based on the 2018/19 LAPOP AmericasBarometer survey of Brazil | 10,000 × 10 |

Most of the book's examples simulate their data inside a design declaration
(`DeclareDesign`), so these six data sets are all the files there are.

## Original code

[`original/`](original/), 163 files:

- `book/`: the book's Quarto source from the authors' GitHub repository
  ([DeclareDesign/book](https://github.com/DeclareDesign/book)), 32 `.qmd`
  chapters with the R code in their chunks, plus `scripts_declarations/`, one
  R script per numbered design declaration (Declaration 2.1 to 23.1), and the
  helper scripts in `scripts/`. No licence stated.
- `rdss/`: the companion package's helper functions and help pages. MIT.

## Gaps

- The book's diagnosis results, which `rdss::get_replication_file()` loads
  from Harvard Dataverse (doi:10.7910/DVN/HYVPO5), are saved R objects
  (declarations and simulation results), not data, and are not downloaded.
- `fairfax` is a map: `read()` gives its attribute columns, and its
  `geometry` column holds the raw R polygon objects.
- `la_voter_file` and `lapop_brazil` appear only in the package's help
  pages, not in the book's analyses, and are not used.
