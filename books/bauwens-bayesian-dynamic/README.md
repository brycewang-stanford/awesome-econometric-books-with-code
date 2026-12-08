# Bauwens, Lubrano & Richard, *Bayesian Inference in Dynamic Econometric Models* — in StatsPAI

<img src="cover.jpg" alt="Cover of Bayesian Inference in Dynamic Econometric Models" width="180" align="right">

Luc Bauwens, Michel Lubrano and Jean-François Richard, *Bayesian Inference in
Dynamic Econometric Models* (Oxford University Press, Advanced Texts in
Econometrics, 1999). <https://academic.oup.com/book/6350>

The authors' GAUSS programs (Chapters 7 and 9) and the Chapter 8 data
are re-run in Python, with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) where it has the
model, and checked against Stata 18, one number at a time.

**Parity with Stata: 27 of 27 results identical (✅, relative difference
≤ 1e-4; most agree to 1e-10).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-bauwens-bayesian-dynamic-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-bauwens-bayesian-dynamic-done.md).

StatsPAI has none of the book's Bayesian models (heteroskedasticity of
unknown form, ARCH posteriors, the cointegration posterior), so most of the
port is hand-coded NumPy written line by line from the GAUSS code, and the
Stata reference computes the same thing in Mata. StatsPAI carries the parts
it has: weighted and ordinary least squares, the F test, an unconstrained
ARCH(3) and the Johansen estimates (`sp.regress`, `sp.test`, `sp.garch`,
`sp.vec`, `sp.sumstats`).

## Run it

```bash
pip install -r ../../requirements.txt
python bld_data.py                        # downloads the data once, writes CSV copies for Stata
python ch07_heteroskedasticity_arch.py    # or open notebooks/ch07_heteroskedasticity_arch.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`do ch07.do` from that
folder, after `python bld_data.py`). They read the CSV copies and, for the
two samplers, the random numbers NumPy drew (`<cache>/csv/rand_*.csv`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 7 | [Heteroskedasticity and ARCH](ch07_heteroskedasticity_arch.py): §7.2.4 electricity demand with variance ∝ DTOT^γ; §7.3 ARCH posteriors (formulas 7.43, 7.48, 7.49); Student-t GARCH ML (7.64); §7.6.3 heteroskedasticity test | [ipynb](notebooks/ch07_heteroskedasticity_arch.ipynb) | [do](stata/ch07.do) | 16/16 ✅ |
| 8 | [The data of the applications](ch08_data.py): French consumption; Δ₄ of US GNP and IPI rebuilt from the raw series | [ipynb](notebooks/ch08_data.ipynb) | [do](stata/ch08.do) | 2/2 ✅ |
| 9 | [Bayesian cointegration](ch09_cointegration.py): Belgian money demand (Tables 9.1, 9.2) and import demand (Tables 9.3, 9.4) | [ipynb](notebooks/ch09_cointegration.ipynb) | [do](stata/ch09.do) | 9/9 ✅ |

The other chapters have no published code or data.

**How the comparison works.** Posteriors with up to four parameters are
computed by the book's own rules (trapezoid, Simpson) on the same grids in
NumPy and in Mata; where the book used a griddy-Gibbs sampler on two or four
parameters (§7.3.6, money demand), the same box is integrated directly, so
the result is the exact posterior moment and the book's sampled value lies
within its Monte Carlo error. The two samplers kept as samplers (the
truncated Student draws of §7.2.4 and the 8-parameter griddy-Gibbs of the
import model) consume uniforms, normals and chi-squares drawn once by NumPy
(fixed seed) and read by Mata, so both sides make the same draws. Maximum
likelihood fits and posterior modes use `scipy.optimize` and Mata
`optimize()`, with standard errors from the inverse Hessian.

**Against the book.** Every deterministic number of the `.OUT` files is
reproduced to the printed digits: E(γ | y) = 0.9070 (0.1054); the ARCH
posteriors of 7.43 and 7.49; the MLEs of 7.48 and 7.64 (with the exact log
gamma function in place of the program's Stirling series); the F(3, 369) =
8.403 of §7.6.3; W₀, W₁ and the posterior modes of Chapter 9 (the imports
standard errors are up to 4 % larger than the book's, which come from
GAUSS `maxlik`'s numerical Hessian). Sampled values agree within Monte
Carlo error (e.g. the truncated means of §7.2.4: 4.865 vs the book's 4.937
with a posterior sd of 2.29 and 2,000 draws; the money demand's
exact posterior mean of θ₁, 0.9358 (sd 0.1657), against the book's Gibbs
0.9407 (0.1697)).

## Differences from the book's programs

- **Book bug, imports sampler.** `POST` in `Ch9Imports/CVAR.PRG` sets
  `beta[5,2]` twice and never `beta[3,2]`, so in the book's Gibbs output γ_f
  is its prior (mean 0.00023, sd 0.1026). The port samples the intended
  posterior (the kernel of `LPOST`, which the program uses for the mode);
  its γ_f column differs from Table 9.3.
- **Base-10 logs.** The imports program uses GAUSS's `log`, which is
  base 10. The port does the same, which reproduces the printed W₀ and W₁;
  θ, α and the posterior do not depend on the base.
- **Mislabelled column.** `CDAH.G` prints the correlation of each draw with
  column 19 (β₁₉) under the label "correlation between gamma and beta"; both
  are reported (`c19_*`, `cg_*`).
- **The ARCH test** of §7.6.3 uses P_t = x_t'(X'X)x_t, not the leverage
  x_t'(X'X)⁻¹x_t; reproduced as written. The "kurtosis" of `ARCH.prg` is
  3·E(y⁴)/E(y²)².
- **Figure 8.5 data.** The GNP column of `FIG5C8.DAT` is shifted by one
  quarter: the value labelled 1961.1 is the growth from 1960Q2 to 1961Q2
  (100 × Δ₄ log, matching to 1e-5); the IPI column is aligned.
- **Mean log-likelihoods** printed by `maxlik` divide by 377, the full
  sample, not by the 374 (ARCH) or 376 (GARCH) terms of the likelihood.

## Not covered

- The six-parameter griddy-Gibbs posterior of the Student-t GARCH
  (`GGARCHS.prg`): a six-dimensional grid is out of reach and the book's
  draws cannot be reproduced; its MLE is reproduced.
- The BRP poly-t results of Table 9.1 (`Bmbook.out`): BRP is a DOS program.
- The Johansen estimate of the imports model with its seasonal dummies:
  `sp.vec` has no exogenous or seasonal terms, so the anchor drops them.
- The random-number generators of Appendix B, the Chapter 8 models (no
  code published) and the graphs.

## Data

```bash
python bld_data.py      # downloads the data once into ~/.cache/bld-data (or $BLD_CACHE)
```

```python
from bld_data import read
fx = read("excusdgm")
```

Bauwens publishes part of the book's data and programs on his page,
<https://perso.uclouvain.be/luc.bauwens/Bayes/bayesian.htm>, one zip file
per example. [`bld_data.py`](bld_data.py) downloads the five zip files that
hold data (2.5 MB) and reads the files the way the GAUSS programs do (`load
x[r,c] = file`). 8 data sets:

| Data set | Book | Contents | Rows × cols |
|---|---|---|---|
| `wd` | §7.2.4 | end-use electricity demand on working days (`WD.ASC`); `CDAH.G` picks and orders the columns | 282 × 20 |
| `excusdgm` | §7.3, 7.6.3 | USD/DM exchange rate and its first difference, monthly from 1960 | 378 × 3 |
| `france_consumption` | §8.5.1 | France, real consumption, nominal disposable income, deflator, 1946Q1–1991Q4 | 184 × 4 |
| `fig5c8` | §8.5.2, Fig. 8.5 | annual differences of US GNP and IPI, 1961Q1–1994Q1 | 133 × 3 |
| `usargdp` | §8.5.2 | US real GDP, 1960Q1–1994Q1 (source of `fig5c8`) | 137 × 2 |
| `usaipi` | §8.5.2 | US industrial production, 1960M1–1994M3 (source of `fig5c8`) | 411 × 2 |
| `money_demand` | §5, 9.3.5.1 | Belgian money, GNP, CPI and interest rate, 30 annual observations | 30 × 4 |
| `imports` | §9.3.5.2 | Belgian imports, prices, income, exchange rate, seasonal dummies, 81 quarters | 81 × 8 |

`path("WD.ASC")` etc. give the raw files. In `france_consumption` the
authors' missing-value code −9999.99 becomes `NaN` (12 quarters of
disposable income).

## Original code

[`original/`](original/) holds 35 files, one folder per zip file: the GAUSS
programs (`.prg`, `.g`) for the heteroskedasticity example (§7.2.4), the
ARCH/GARCH examples (§7.3, 7.6.3), the money demand (§9.3.5.1) and import
demand (§9.3.5.2) examples and the random number generators of Appendix B;
the BRP command file for the money demand example; the authors' read-me files;
and the `.OUT` files with the programs' printed results.

## Gaps

- The page offers "part of the data and programs". Chapter 8 has data but no
  programs; the other chapters have neither. The rest is available from the
  authors on request only.
- The years of the money demand data and the quarters of the import data
  are not given in the files or read-me files.
- The programs are in GAUSS and the money demand's poly-t results come from
  BRP, a DOS executable; neither can be run here.
