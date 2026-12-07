# Blair, Coppock and Humphreys, *Research Design in the Social Sciences* — data and original code

<img src="cover.jpg" alt="Cover of Research Design in the Social Sciences" width="180" align="right">

Graeme Blair, Alexander Coppock and Macartan Humphreys, *Research Design in
the Social Sciences: Declaration, Diagnosis, and Redesign* (Princeton
University Press, 2023). Free online: <https://book.declaredesign.org/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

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
- The book's examples are written in DeclareDesign, which simulates a design
  many times; a StatsPAI version would replace the estimation step
  (`estimatr::lm_robust`, `difference_in_means`, ...) inside a Python
  simulation loop, and parity with Stata is possible only for single draws
  with fixed seeds exported to CSV.
