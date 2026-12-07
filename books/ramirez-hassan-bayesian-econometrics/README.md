# Ramírez-Hassan, *Introduction to Bayesian Econometrics* — data and original code

<img src="cover.jpg" alt="Cover of Introduction to Bayesian Econometrics" width="180" align="right">

Andrés Ramírez-Hassan, *Introduction to Bayesian Econometrics: A GUIded
Toolkit using R* (online book, CC BY-NC-SA 4.0).
<https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/>

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bst_data.py      # downloads the data once into ~/.cache/bst-data
```

```python
from bst_data import read, names
df = read("1ValueFootballPlayers")
```

The chapters read their data straight from the author's GitHub repository
[BEsmarter-consultancy/BSTApp](https://github.com/BEsmarter-consultancy/BSTApp)
(`besmarter/BSTApp` redirects there). [`bst_data.py`](bst_data.py) downloads
the same files at a fixed commit (`349106c`, 21 April 2026): 27 real data
sets from `DataApp/`, 30 simulated templates from `DataSim/` and the Antioquia
shapefile, 9.6 MB in all. The name of a data set is its file name without
`.csv`.

Real data sets (`DataApp/`) and the sections that use them (in the printed code or
through the GUI):

| Data set | Used in | Rows × cols |
|---|---|---|
| `1ValueFootballPlayers` | §6.1, 6.8, 6.9 | 335 × 13 |
| `2HealthMed` | §6.3, 6.6 | 12,975 × 22 |
| `3Fishing` | §6.4 | 1,182 × 10 |
| `4Institutions` | §7.1 | 64 × 7 |
| `5Institutions`, `6Institutions` | §7.2, 7.6 | 64 × 9, 64 × 6 |
| `7HealthMed` | §7.4 | 25,950 × 9 |
| `8PublicCap` | §9.1 | 816 × 8 |
| `9VisitDoc` | §9.2 | 32,837 × 20 |
| `10ExportDiversificationHHI`, `11…`, `12…Instr` | §10.2, 10.6 | 104 × 37, 22, 16 |
| `13InternetMed`, `14ValueFootballPlayers` | §10.6 | 5,000 × 19, 335 × 27 |
| `15Fertil2` | not named in the book | 1,781 × 20 |
| `16INTDEF` | §8.1, 8.2 | 49 × 4 |
| `17ExcRate` | §8.6 | 524 × 4 |
| `19ExchangeRateCOPUSD` | §10.6 | 227 × 17 |
| `18USAfiscal` | §8.4 | 306 × 5 |
| `401k` | §13.3, 13.4, 13.9 | 9,915 × 45 |
| `Conflict` | §13.7 | 130 × 37 |
| `DataOddsLIVvsMAN` | §4.2 | 24 × 4 |
| `ExchangeRate` | §14.1 | 524 × 4 |
| `MarijuanaColombia` | §11.1, 11.2 | 1,156 × 11 |
| `MiningDataCarlin` | §5.1, 5.4 | 112 × 2 |
| `Utilities` | §4.3, 7.2 | 2,103 × 15 |
| `UtilitiesSURapp` | not named in the book | 1,574 × 30 |
| `antioquia` | §14.2 (attribute table of the shapefile) | 124 × 57 |

The 30 `DataSim/` templates (`11SimNormalmodel` … `54SimPoissonBMA`) are
the simulated data sets of the GUI, one for each model; the scripts that
simulate them are in `original/BSTApp/DataSim/`. `python bst_data.py` lists
all of them with their sizes.

## Original code

[`original/`](original/) holds 118 files:

- `chapters/`: the R code printed in the online book, one file per web page
  that has code (51 pages, from §2.4 to §14.2).
- `BSTApp/`: the author's BEsmarter GUI (a Shiny app, GPL-3) that the
  chapters use, and the scripts in `BSTApp/DataSim/` that simulate its
  template data sets.

## Gaps

- The book loads the data from the repository's moving `master` branch; the
  module uses a fixed commit instead, so a later change by the author will
  not show up here until `COMMIT` is moved.
- `read("antioquia")` returns only the attribute table. The polygons are in
  `path("antioquia.shp")` and need a GIS reader such as geopandas, which is
  not among this repository's requirements.
- Some sections simulate their data inside the code (no file to download).
