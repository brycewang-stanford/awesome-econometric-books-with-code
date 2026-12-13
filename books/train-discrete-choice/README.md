# Train, *Discrete Choice Methods with Simulation* — in StatsPAI

<img src="cover.jpg" alt="Cover of Discrete Choice Methods with Simulation" width="180" align="right">

Kenneth E. Train, *Discrete Choice Methods with Simulation* (2nd ed.,
Cambridge University Press, 2009). The chapters are free to read at
<https://eml.berkeley.edu/books/choice2.html>. Train's four exercises for
the book (written up in R by Train and Croissant in the package mlogit)
and his own Matlab code for mixed logit by maximum simulated likelihood
are re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.51.1): 37 of 41 results identical, 2 within 1e-2, 2 differ
(both in the multinomial probit, where Stata's simulation-based `cmmprobit`
does not converge; not a StatsPAI difference).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).
The porting plan is in [`PORTING.md`](PORTING.md).

## Run it

```bash
pip install statspai jupytext rdata
python dcm_data.py               # downloads the data once, writes CSV copies for Stata
python ch04_gev.py               # or open notebooks/ch04_gev.ipynb
```

The Stata reference runs need the SSC package `mixlogit`
(`ssc install mixlogit`); run `python dcm_data.py` before the do-files in
[`stata/`](stata/). [`dcfit.py`](dcfit.py) holds the book's helpers (long
format, shares, numbers in the shape `tools/compare.py` compares).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Logit: Exercise 1, heating systems](ch03_logit.py) | [ipynb](notebooks/ch03_logit.ipynb) | [do](stata/ch03.do) | 17/17 ✅ |
| 4 | [GEV: Exercise 2, nested logit for heating and cooling](ch04_gev.py) | [ipynb](notebooks/ch04_gev.ipynb) | [do](stata/ch04.do) | 12/12 ✅ |
| 5 | [Probit: Exercise 4, multinomial probit for mode choice](ch05_probit.py) | [ipynb](notebooks/ch05_probit.ipynb) | [do](stata/ch05.do) | 1 ✅ · 2 ⚠️ · 2 ❌ |
| 6 | [Mixed logit: Exercise 3, electricity suppliers](ch06_mixed_logit.py) | [ipynb](notebooks/ch06_mixed_logit.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 10 | [Simulation-assisted estimation: Train's mixed logit by MSL (`mxlmsl`)](ch10_simulation_estimation.py) | [ipynb](notebooks/ch10_simulation_estimation.ipynb) | [do](stata/ch10.do) | 2/2 ✅ |

Chapters 1–2, 7–9, 11, 13 and 14 have no code or data from Train (theory,
numerical maximisation, drawing from densities, individual-level
parameters, endogeneity, EM); Chapter 12 is not covered (below).

How the comparison is set up:

- **Logit and nested logit** (Ch. 3, 4): `sp.clogit` and `sp.nlogit`
  against `clogit` and `nlogit` on the same long data. The alternative
  constants and income interactions are built as variables on both sides
  (the same model as `cmclogit ..., basealternative() casevars()`).
  `nlogit` runs with tight convergence criteria: with its defaults it stops
  short of the maximum in Exercise 2(c).
- **Mixed logit** (Ch. 6, 10): `sp.mixlogit(n_draws=100, halton_burn=15,
  halton_shift=False, robust=False)` uses the Halton draws of Stata's
  `mixlogit ..., nrep(100) burn(15)`, so both maximise the same simulated
  likelihood. Neither reproduces the draws of R's mlogit or Train's MLHS
  draws, so the book's own numbers are matched only up to simulation
  error. Standard deviations are reported positive on both sides; in
  Ch. 10, Stata's default start ends on the negative-sign branch of the
  simulated likelihood at a lower maximum, and the reference is its rerun
  from its own estimates with the signs made positive (see the chapter).
- **Multinomial probit** (Ch. 5): `sp.mprobit` integrates the
  probabilities numerically, Stata's `cmmprobit` simulates them.

What the differences are:

- ❌ `ex5_1`, `ex5_1_cov`; ⚠️ `ex5_3_share`, `ex5_4_share`: **not a
  StatsPAI difference.** `cmmprobit` (2,000 Hammersley points) does not
  converge on this model: after 25 iterations its simulated likelihood only
  "backs up" (also from StatsPAI's estimates, also with 3,000 points), and
  its Hessian is singular where it stops (no standard error for `lnl3_3`).
  The coefficients agree to 6e-2 (cost, time and the constants to 3e-3), the
  log likelihoods to 2.5e-5 (`ex5_1_ll` ✅), the shares to 3e-4, and the
  shares after the car's cost doubles (Exercise 4(d)) to 1.4e-3; Stata's
  standard errors are not usable (cost 0.0919 against 0.1024).

Not covered:

- **No Stata reference:** the models `Elec.mxl3`–`Elec.mxl5` of Exercise 3
  (uniform `wk`, lognormal `tod`/`seas`, correlated coefficients) and their
  tests. StatsPAI 1.48.0 has the uniform mixing distribution
  (`sp.mixlogit(random_dist={"wk": "uniform"})`), but SSC `mixlogit`, whose
  Halton draws `sp.mixlogit` reproduces, has no uniform coefficient, and
  Stata's `cmmixlogit` draws its own points, so it maximises another
  simulated likelihood.
- **No StatsPAI function:** the score (LM) tests of Exercises 1 and 3;
  hierarchical Bayes mixed logit (Chapter 12, Train's `mxlhb.m`; Stata's
  `bayes:` does not support `mixlogit` either).
- **Simulation runs that only show R's simulation error:** Exercise 4(b)
  (the probit with a second seed).
- Plots.

## Data

```bash
pip install -r ../../requirements.txt
python dcm_data.py      # downloads the data once into ~/.cache/dcm-data
```

```python
from dcm_data import read
vehicle = read("vehicle")       # one row per alternative per choice situation
heating = read("Heating")
```

The book prints no data. Its data come from two places, both downloaded by
[`dcm_data.py`](dcm_data.py) (5 data sets, 0.4 MB):

| Data set | Source | Used for | Rows × cols |
|---|---|---|---|
| `vehicle` | `data.txt` in Train's Matlab archives `train_mxlmsl_06.zip` and `train_mxlhb_06.zip` ([page](https://eml.berkeley.edu/Software/abstracts/train1006mxlmsl.html)) | mixed logit by MSL (Ch. 6, 10) and by hierarchical Bayes (Ch. 12): stated-preference choice among 3 vehicles | 4,452 × 11 |
| `Heating` | R package mlogit 2.0-0 | Exercise 1, multinomial logit | 900 × 21 |
| `HC` | mlogit | Exercise 2, nested logit | 250 × 18 |
| `Electricity` | mlogit | Exercise 3, mixed logit | 4,308 × 26 |
| `Mode` | mlogit | Exercise 4, multinomial probit | 453 × 9 |

`vehicle` is the matrix `XMAT` of Train's code; its columns are named after
the comments in `mxlmsl.m` (person, choice situation, chosen, −price,
−operating cost, range, electric, gas, hybrid, high performance, medium or
high performance). The mlogit data are read from the package's `.rda` files
with the `rdata` package (from the CRAN mirror
<https://github.com/cran/mlogit>, release 2.0-0), in the wide format the
exercises start from.

## Original code

[`original/`](original/) holds 31 files:

- `mxlmsl/`: Train's Matlab code for mixed logit by maximum simulated
  likelihood, with his `ReadMe.txt` and `myrunKT.out`, the output of his own
  run.
- `mxlhb/`: the same for mixed logit by hierarchical Bayes.
- `mlogit/`: Train's four exercises for the book, written up in R by Train
  and Yves Croissant in the package mlogit (Quarto sources and the extracted
  R code; GPL ≥ 2).

## Gaps

- Only the mixed logit (MSL and hierarchical Bayes) has code from the author.
  Train's third Matlab archive, mixed logit with a flexible mixing
  distribution (`flexcodes.zip`), belongs to a 2016 paper, not to the book,
  and is left out.
- The other chapters (logit, GEV, probit, EM algorithms, endogeneity) have
  no published code or data beyond the four exercises.
- The Matlab code needs the Optimization Toolbox; it is kept to be read, not
  run.
