# Bogetoft and Otto, *Benchmarking with DEA, SFA, and R* — data and original code

<img src="cover.jpg" alt="Cover of Benchmarking with DEA, SFA, and R" width="180" align="right">

Peter Bogetoft and Lars Otto, *Benchmarking with DEA, SFA, and R* (Springer, 2011).
<https://doi.org/10.1007/978-1-4419-7961-2>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI
version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python dea_data.py      # downloads the data once into ~/.cache/dea-data
```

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
