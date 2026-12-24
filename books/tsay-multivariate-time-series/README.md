# Tsay, *Multivariate Time Series Analysis with R and Financial Applications* — in StatsPAI

<img src="cover.jpg" alt="Cover of Multivariate Time Series Analysis with R and Financial Applications" width="180" align="right">

Ruey S. Tsay, *Multivariate Time Series Analysis with R and Financial
Applications* (Wiley, 2014).
[Author's book page](https://faculty.chicagobooth.edu/ruey-s-tsay/research/multivariate-time-series-analysis-with-r-and-financial-applications)
· R package [MTS](https://cran.r-project.org/package=MTS). The author's R
sessions, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 121 of 121 results identical.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python mts_data.py             # downloads the book's data once and writes the CSV copies Stata reads
python ch02_var.py             # or open notebooks/ch02_var.ipynb
```

The Stata reference runs are in [`stata/`](stata/): run `python mts_data.py`
first, then `stata-mp -b do ch02.do` from that folder. The data go to
`~/.cache/mts-data` (or `$MTS_CACHE`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Multivariate linear time series](ch01_linear_ts.py) | [ipynb](notebooks/ch01_linear_ts.ipynb) | [do](stata/ch01.do) | 1/1 ✅ |
| 2 | [Stationary vector autoregressive time series](ch02_var.py) | [ipynb](notebooks/ch02_var.ipynb) | [do](stata/ch02.do) | 37/37 ✅ |
| 3 | [Vector autoregressive moving-average time series](ch03_varma.py) | [ipynb](notebooks/ch03_varma.ipynb) | [do](stata/ch03.do) | 16/16 ✅ |
| 5 | [Unit-root nonstationary processes](ch05_unit_roots.py) | [ipynb](notebooks/ch05_unit_roots.ipynb) | [do](stata/ch05.do) | 27/27 ✅ |
| 6 | [Factor models and selected topics](ch06_factor.py) | [ipynb](notebooks/ch06_factor.ipynb) | [do](stata/ch06.do) | 30/30 ✅ |
| 7 | [Multivariate volatility models](ch07_mvol.py) | [ipynb](notebooks/ch07_mvol.ipynb) | [do](stata/ch07.do) | 10/10 ✅ |

Chapter 4 (structural specification of VARMA models: Kronecker indices and
scalar component models) has no StatsPAI counterpart and is not covered.
The book-local Stata helpers that export the results are in `stata/*.ado`,
the Python helpers that shape StatsPAI's results the same way in
[`mtsfit.py`](mtsfit.py).

There are no differences left. The ML factor loadings of Chapter 6
(`ex6_6_loadings`) are compared with `sp.factor(order="stata")`, which orders
the factors as Stata's `factor, ml` does; the default order is R's and the
book's.

How the book's printed numbers compare (each chapter says more):

- MTS `VARorder` computes ln|Σ̃_p| on the common sample but puts the full
  length into the penalty and drops the likelihood constants; the book's
  tables are rebuilt exactly from `varsoc`'s log likelihoods (`*_mts`).
- MTS `VAR` reports coefficient standard errors with the divisor
  T − (kp + 1) (`sp.var(se_df="r")`, Stata `var, dfk`) and Σ̂ with T.
- `ECMvar1` pads the first difference with a zero, starts the sample one
  row early and demeans w_t when there is no constant; the port builds the
  same data in Python and Stata, so the coefficients are the book's.
- `VARpred`'s standard errors ignore parameter uncertainty; Stata's
  `fcast compute` and `forecast(param_uncertainty=True)` include it.
- The book's impulse responses and variance decompositions are those of
  the refined (zero-restricted) model `refVAR`; here they are those of the
  unrestricted VAR(2).
- The refined models (`refVAR`, `refVARX`) keep the book's zeros.
  `sp.var(constraints=)` and Stata's `var, constraints()` fit the system by
  iterated SUR; MTS fits each equation by least squares, so the book's
  refined estimates differ slightly.
- Stata has no multivariate portmanteau or multivariate ARCH test: `mq` and
  `MarchTest` are checked against MTS's formulas computed in Mata on Stata's
  residuals (`stata/pmq.ado`, `stata/pmarch.ado`).
- `princomp` divides by n, `pca` and `sp.pca` by n − 1 (eigenvalues
  differ by n/(n − 1); proportions and vectors are the same).
- Stata's `factor, ml` stops about 1e-4 short of the maximum with its
  default tolerances; the do-file tightens them (`tolerance(1e-14)`).
- Reproduced to the printed digits: the theoretical Γ₀, Γ₁ of Chapter 2,
  `mq`'s Q(m) table, `VARchi` (15.16379, 31.68739), ADF/PP and Johansen
  statistics of Chapter 5, `factanal` uniquenesses and loadings, `SWfore`'s
  five MSEs, all four `MarchTest` statistics (Q(10) 38.06663, 244.7878),
  `dccPre`'s GARCH(1,1) estimates.

Not covered (no StatsPAI 1.48.0 counterpart unless noted): VMA and VARMA
estimation, `Eccm`, `refVARMA` and seasonal VARMA (Chapters 3 and 6); all of
Chapter 4; `refECMvar1` (zero restrictions on an error-correction model);
`BVAR` with MTS's conjugate prior (`sp.bvar(prior="conjugate")` exists, but
Stata has no closed-form conjugate BVAR to check it against);
`VARXorder`, `REGts` / `refREGts`, `Vmiss` / `Vpmiss`; `hfactor` and `apca`;
the MCMC clustering of `mbcluster.r`; `EWMAvol`, `BEKK11`, `MCholV`, the DCC
models of `dccFit`, `gogarch`, `mtCopula`, `comVol` and `MCHdiag`
(Chapter 7). Examples on simulated data (`rnorm`) and the plots are not
reproduced.

## Data

```python
from mts_data import read
gdp = read("q-gdp-ukcaus")      # quarterly real GDP of the UK, Canada and the US, 1980-2011
```

**Where the data come from.** Tsay posts one zip file of data per chapter on
the book's page at Chicago Booth. [`mts_data.py`](mts_data.py) downloads the
seven files (about 0.4 MB) once and unpacks chapter N into
`~/.cache/mts-data/chN/`. `read(name)` reads a file the way the book's R
commands do (`read.table(..., header=T)`; a first line of numbers means no
header, columns `V1`, `V2`, ...); `scan(name)` returns the numbers as R's
`scan()` does. `python mts_data.py` also writes CSV copies of the data sets
the do-files use into `~/.cache/mts-data/csv/`. The site gives no version or
date, so nothing can be pinned.

50 data sets:

| Ch. | Data sets |
|---:|---|
| 1 | `m-hstarts-3divisions`, `m-pgspabt`, `m-unemp-states`, `ch1/q-fdebt`, `q-gdpunemp` |
| 2 | `m-3state-un`, `m-cpitb3m`, `m-ip4comp`, `ch2/q-fdebt`, `q-gdp-ukcaus`, `q-gpsavedi`, `q-rgdp-brkris` |
| 3 | `m-dec125910-6111`, `m-dec15678-6111`, `m-dspi`, `m-hsmort7112`, `m-ibmko-0111`, `m-ip3comp`, `m-pce`, `ushog` |
| 4 | `aa-3rv`, `flourc`, `m-3state-un`, `q-gdp-ukcaus` |
| 5 | `a-rgdp-per-4`, `d-bhpvale-0206`, `d-sp500-0412`, `d-vix-0412`, `m-bnd`, `m-dspi`, `m-pce`, `m-popmen`, `m-popwomen`, `q-4macro`, `q-gdp-ukcaus`, `q-ungdp-4812` |
| 6 | `a-rgdp-14`, `m-amdur`, `m-apca40stocks`, `m-excess-10c-9003`, `m-gasoil`, `m-houst-nsa`, `m-hsoldhst6312`, `m-napm-8812`, `m-sp100y2011`, `m-tenstocks`, `m-unempstatesAdj`, `m-unippmitcu-6712` |
| 7 | `d-xomspaapl`, `m-bndpgsp-6211`, `m-bndpgspabt`, `m-dec125910-6111`, `m-ibmsp-6111`, `m-ibmspko-6111`, `m-pgspabt-6211`, `w-fx7` |

Files that two chapters share are identical, except `q-fdebt`: Chapter 1's
version has five columns and Chapter 2's four, so it is read as
`ch1/q-fdebt` or `ch2/q-fdebt`. `python mts_data.py` prints every data set
with its size.

## Original code

[`original/`](original/): the author's R commands for Chapters 1-7
(`rcommands_ch1.txt` ... `rcommands_ch7.txt`, R sessions with their output)
and the helper script `mbcluster.r`, from the book's page (8 files). The
book's own functions (VAR, VARMA, factor models, multivariate volatility) are
in the CRAN package MTS and are not copied here.

## Gaps

- A few file names in the R commands differ from the posted files
  (`w-7fx.txt` is posted as `w-fx7.txt`); some examples use the copies in the
  MTS package (`data("mts-examples")`: `qgdp`, `ibmspko`, `tenstocks`), which
  hold the same numbers as the posted files.
- The author's site gives no licence for the data or the commands.
