# Heiss and Brunner, *Using Julia for Introductory Econometrics* — data and original code

<img src="cover.jpg" alt="Cover of Using Julia for Introductory Econometrics" width="180" align="right">

Florian Heiss and Daniel Brunner, *Using Julia for Introductory
Econometrics* (1st ed., self-published, 2023). Book site:
<https://urfie.net/> (free to read online; PDF:
<https://urfie.net/downloads/PDF/UJfIE_web.pdf>).

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet. The book follows Wooldridge's *Introductory
Econometrics* chapter by chapter, like its Python and R siblings
([`heiss-using-python-intro-econometrics`](../heiss-using-python-intro-econometrics/),
[`heiss-using-r-intro-econometrics`](../heiss-using-r-intro-econometrics/)),
which already have StatsPAI versions.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python hj_data.py      # writes CSV copies into ~/.cache/heiss-julia-data
```

```python
from hj_data import read, names
df = read("wage1")
```

The Julia scripts load Wooldridge's data sets with the Julia package
WooldridgeDatasets. [`hj_data.py`](hj_data.py) takes the same data sets
from the Python package `wooldridge`, already in `requirements.txt`, with no
download. Both packages are ports of the R package wooldridge. The list in
`hj_data.py` holds every `wooldridge("...")` call in the scripts: 37 data
sets, the same ones the Python edition uses. Three files the scripts expect
in a local `data/` folder are downloaded once into
`~/.cache/heiss-julia-data` (or `$HEISS_JULIA_CACHE`). These are `sales.csv`
and `sales.txt` (Chapter 1) from the book's site, and `CPS1985.csv`
(Chapter 7, R's `AER::CPS1985`) from the Rdatasets archive at a fixed
commit. `path(name)` writes a CSV copy of any data set, 4.2 MB for all 40.

| Source | Data sets |
|---|---|
| `wooldridge` (PyPI) | `401k`, `401ksubs`, `affairs`, `attend`, `audit`, `barium`, `bwght`, `card`, `ceosal1`, `cps78_85`, `crime1`, `crime2`, `crime4`, `fertil3`, `gpa1`, `gpa2`, `gpa3`, `hprice1`, `hprice2`, `hseinv`, `intdef`, `inven`, `jtrain`, `kielmc`, `lawsch85`, `meap93`, `mlb1`, `mroz`, `nyse`, `phillips`, `prminwge`, `rdchem`, `recid`, `smoke`, `vote1`, `wage1`, `wagepan` |
| urfie.net | `sales` (6 × 4), `sales_txt` (6 × 4) |
| Rdatasets (AER) | `CPS1985` (534 × 11) |

## Original code

[`original/`](original/) holds the authors' Julia scripts, 204 `.jl` files
in one folder per chapter, from the book's download zip
(<https://urfie.net/downloads/JlSource/UJfIE-downloads.zip>). The same code
is on GitHub in [danielbr2/U.FIE](https://github.com/danielbr2/U.FIE/tree/main/Julia).
The zip also holds the Python and R versions of Chapter 1's speed
comparison and Chapter 19's Jupyter example.

## Gaps

- Four scripts download stock prices from Yahoo Finance at run time:
  `01/Import-StockData.jl`, `10/Example-StockData.jl`,
  `11/Example-EffMkts.jl` and `12/Example-ARCH.jl`. Those series can change
  and are not stored here.
- The Julia package WooldridgeDatasets and the Python package `wooldridge`
  are separate ports of the same R data. That they match value for value
  has not been checked.
