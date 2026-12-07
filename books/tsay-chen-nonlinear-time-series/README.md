# Tsay and Chen, *Nonlinear Time Series Analysis* — data and original code

<img src="cover.jpg" alt="Cover of Nonlinear Time Series Analysis" width="180" align="right">

Ruey S. Tsay and Rong Chen, *Nonlinear Time Series Analysis* (Wiley, 2018).
[Authors' book page](https://faculty.chicagobooth.edu/ruey-s-tsay/research/nonlinear-time-series-analysis)
· R package [NTS](https://cran.r-project.org/package=NTS)

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python nts_data.py      # downloads the data once into ~/.cache/nts-data
```

```python
from nts_data import read, scan
gdp = read("GDPC1")             # U.S. real GDP, quarterly, 1947-2015
cu = scan("copper1800t1996")    # a file of numbers, as R's scan() reads it
```

**Where the data come from.** The authors post one zip file of data per
chapter on the book's page at Chicago Booth. [`nts_data.py`](nts_data.py)
downloads the eight files once and unpacks chapter N into
`~/.cache/nts-data/chN/`: 23 MB to download, 102 MB unpacked, almost all of
it the two years of daily stock returns of Chapter 6. `read(name)` reads a
file the way the book's R commands do (`read.table(..., header=T)` for text
files, `read.csv` for CSV; a first line of numbers means no header);
`scan(name)` returns the numbers as R's `scan()` does. The site gives no
version or date, so nothing can be pinned.

41 data sets:

| Ch. | Data sets |
|---:|---|
| 1 | `campy`, `gasfur`, `globaltemp1880-2017`, `PPIACO`, `q-unrate`, `SPY0717`, `ch1/w-coilwti` |
| 2 | `aa-3rv`, `copper1800t1996`, `F-F_6_Portfolios`, `F-F_Factors`, `GDPC1`, `INDPRO`, `m-adip`, `m-precipitationLondon`, `Unempduration` |
| 3 | `GDPC1`, `m-gmsp6708`, `m-riskfree3m-6708`, `OUTMS`, `q-unempdur`, `SN_y_tot_V2.0`, `USSLIND`, `w-gasoil-pc` |
| 4 | `AMZN`, `d-Beijing-1317`, `d-Shanghai-1317`, `GDPC1`, `GSPC`, `taq-wba-cpch-feb06-2017`, `unrate-Sept2017`, `ch4/w-coilwti` |
| 5 | `d-amzn0716`, `taq-edeX`, `taq-JBES2011` |
| 6 | `data_example6_2_FF_example`, `data_example6_3_CPI_UEMP_INDP`, `data_example6_3_GDPuse`, `data_example6_4_GDP_panel_nm`, `returns2012_cleaned` (1.67 M rows), `returns2013_cleaned` (1.68 M rows) |
| 7 | `FF_example`, `sp500` |
| 8 | `SPY0717` |

Files that two chapters share are identical, except `w-coilwti` (weekly WTI
oil prices): Chapter 1's file covers fewer weeks (799 rows) than Chapter 4's
(1,548), so it is read as `ch1/w-coilwti` or `ch4/w-coilwti`.

## Original code

[`original/`](original/): the authors' R commands for Chapters 1-8
(`rcommands_ch1.txt` ... `rcommands_ch8.txt`), from the book's page (8
files). The book's own functions (threshold, Markov switching, state-space
and neural-network models, nonlinearity tests) are in the CRAN package NTS and
are not copied here.

## Gaps

- Some names in the R commands differ from the posted files (`Amzn.csv` is
  `AMZN.csv`, `SP500.csv` is `sp500.csv`, `SPY0717.dat` is `SPY0717.txt`,
  `GDP_panel_nm.dat` is `data_example6_4_GDP_panel_nm.dat`).
- The author's site gives no licence for the data or the commands.
