# Tsay, *Multivariate Time Series Analysis with R and Financial Applications* — data and original code

<img src="cover.jpg" alt="Cover of Multivariate Time Series Analysis with R and Financial Applications" width="180" align="right">

Ruey S. Tsay, *Multivariate Time Series Analysis with R and Financial
Applications* (Wiley, 2014).
[Author's book page](https://faculty.chicagobooth.edu/ruey-s-tsay/research/multivariate-time-series-analysis-with-r-and-financial-applications)
· R package [MTS](https://cran.r-project.org/package=MTS)

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python mts_data.py      # downloads the data once into ~/.cache/mts-data
```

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
`scan()` does. The site gives no version or date, so nothing can be pinned.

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
