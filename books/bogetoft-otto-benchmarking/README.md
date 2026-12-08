# Bogetoft and Otto, *Benchmarking with DEA, SFA, and R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Benchmarking with DEA, SFA, and R" width="180" align="right">

Peter Bogetoft and Lars Otto, *Benchmarking with DEA, SFA, and R* (Springer, 2011).
<https://doi.org/10.1007/978-1-4419-7961-2>. The worked examples of the authors' R
package Benchmarking are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata: 10 of 11 results identical, 1 differs (a StatsPAI standard-error
problem).** Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI
(in Chinese):
[`StatsPAI问题汇总-bogetoft-otto-benchmarking-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-bogetoft-otto-benchmarking-done.md).

**Scope: stochastic frontier analysis only.** Most of the book is data envelopment
analysis (DEA), a linear program per firm. StatsPAI has no DEA function (1.47.0 and
its main branch), so the DEA examples are listed under *Not covered* below and filed
as a missing feature; they are not computed here with hand-written code. Only the SFA
part (Chapters 7–8) is ported.

## Run it

```bash
pip install statspai jupytext
python dea_data.py        # downloads the data once, writes CSV copies for Stata
python ch07_sfa.py        # or open notebooks/ch07_sfa.ipynb
```

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 7–8 | [Stochastic frontier analysis](ch07_sfa.py) | [ipynb](notebooks/ch07_sfa.ipynb) | [do](stata/ch07.do) | 10 ✅ · 1 ❌ |

- **7.1** (`sfa.Rd`): the normal–half-normal production frontier of the help page,
  linear in x1 and x2; σ², λ, the LR test of σ_u = 0; the three efficiencies of each
  unit (Battese–Coelli E[exp(−u)\|ε], Jondrow exp(−E[u\|ε]) and the conditional mode
  exp(−M[u\|ε])). R's `rnorm` draws cannot be reproduced, so the data are drawn once
  with NumPy (seed 20110101) and Stata reads the same file: StatsPAI and Stata are
  compared exactly, but the help page's printed numbers are not reproduced.
- **7.2** (`milkProd`): a log Cobb–Douglas frontier of milk on energy, vet and cows,
  and the farms' efficiencies. The help page only builds `x` and `y`; the log
  specification is this port's choice.
- **7.3** (`pigdata`): a log Cobb–Douglas cost frontier, homogeneous in prices.
  Benchmarking's `sfa` fits cost frontiers, but no help page has an example; this one
  is not from the original code.

What the differences are:

- ❌ `ex7_2_milk`: **StatsPAI difference** — estimates and log likelihood match; the
  standard errors of the frontier coefficients are up to 1.1% larger than Stata's.
  `sp.frontier`'s Richardson Hessian uses a fixed step of 1e-3, too large for this
  likelihood; a smaller step at StatsPAI's own estimates gives Stata's numbers.
- `ex7_1_teMode` is computed with NumPy from StatsPAI's estimates: `sp.frontier` has
  no conditional-mode efficiency.
- `ex7_3_pigcost_te`: after a cost frontier Stata's `predict, te` is E[exp(u)\|ε]
  (≥ 1) and StatsPAI's `efficiency("bc")` is E[exp(−u)\|ε] (≤ 1); the do-file computes
  the latter from Stata's estimates.

## Not covered

No StatsPAI function for any of these:

- **DEA** (help-page examples; chapter numbers provisional, no copy of the book was
  available): input-oriented VRS efficiency, slacks and FDH+ (`dea.Rd`), peers and λ
  (`peers.Rd`, `Benchmarking-package.Rd`), excess inputs and outputs (`excess.Rd`),
  the 70 Program Follow Through sites (`charnes1981.Rd`), the efficiency ladder
  (`eladder.Rd`), super-efficiency (`sdea.Rd`), dual and weight-restricted DEA
  (`dea.dual.Rd`), directional efficiency (`dea.direct.Rd`), MEA (`mea.Rd`), the
  additive model (`addModel.Rd`), cost efficiency (`cost.opt.Rd`), the Simar–Wilson
  bootstrap (`dea.boot.Rd`), merger gains (`dea.merge.Rd`, `make.merge.Rd`) and the
  DEA Malmquist indices (`malmq.Rd`, `malmquist.Rd`; `sp.malmquist` is SFA-based).
- **StoNED** (`stoned.Rd`, Chapter 8).
- `outlier.ap` (`outlier.Rd`), the `critValue` / `typeIerror` examples (quantiles of
  random draws) and the plotting functions (`dea.plot`, `eff.dens`, `mea.lines`, ...).

## Data

```bash
pip install -r ../../requirements.txt
python dea_data.py      # downloads the data once into ~/.cache/dea-data
```

`dea_data.sfa_sim()` draws the simulated data of the `sfa` help page with NumPy, and
`python dea_data.py` writes it and CSV copies of the five data sets to
`~/.cache/dea-data/csv/` (or `$DEA_CACHE/csv`) for the do-files in [`stata/`](stata/).

```python
from dea_data import read
milk = read("milkProd")         # as data(milkProd) in R
```

**Where the data come from.** The data sets ship in the authors' CRAN package Benchmarking, which
accompanies the book, as `;`-separated `.csv.gz` files. [`dea_data.py`](dea_data.py) downloads them
from the GitHub mirror of CRAN at release 0.33 (`github.com/cran/Benchmarking`) and reads them as R's
`data()` does; text columns, factors in R, are pandas categoricals.

5 data sets, 44 kB:

| Data set | Rows × cols | Content |
|---|---|---|
| `charnes1981` | 70 × 11 | Program Follow Through school sites (Charnes, Cooper and Rhodes 1981): 5 inputs, 3 outputs |
| `milkProd` | 108 × 5 | Danish milk producers: milk, energy, vet, cows |
| `norWood2004` | 113 × 7 | Norwegian forestry farmers, 2004 |
| `pigdata` | 248 × 19 | pig producers that also grow crops: 6 inputs, 2 outputs, their prices, cost and revenue |
| `projekt` | 101 × 14 | accounting and production data of milk farms (breed, organic or conventional, ...) |

## Original code

[`original/`](original/), 32 files: the help pages of the Benchmarking package (`man/*.Rd`, GPL ≥ 2)
at release 0.33, whose `\examples` sections hold the worked examples of each function (`dea`,
`sdea`, `dea.boot`, `sfa`, `stoned`, `malmq`, `mea`, `cost.opt`, ...) and data set, plus the
package's `DESCRIPTION`. No other code for the book was found.

## Gaps

- Examples whose numbers are typed into the book's text, if any, are not in the package and are not
  covered here. No copy of the book is available here to check.
- No data or code download was found on the publisher's page.
