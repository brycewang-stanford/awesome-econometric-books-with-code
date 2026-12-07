# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing* — data and original code

<img src="cover.jpg" alt="Cover of Bayesian Statistics and Marketing" width="180" align="right">

Peter E. Rossi, Greg M. Allenby and Robert McCulloch, *Bayesian Statistics
and Marketing* (1st ed., Wiley, 2005; 2nd ed. 2024).
<https://onlinelibrary.wiley.com/book/10.1002/0470863692>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bsm_data.py      # downloads the data once into ~/.cache/bsm-data
```

```python
from bsm_data import read
margarine = read("margarine")          # dict: "choicePrice", "demos"
cheese = read("cheese")                # DataFrame
```

The book's data sets ship with the authors' R package
[bayesm](https://cran.r-project.org/package=bayesm).
[`bsm_data.py`](bsm_data.py) downloads the package's `data/` files at release
3.1-7 from the CRAN mirror on GitHub (<https://github.com/cran/bayesm>) and
reads them with the `rdata` package, so R is not needed. 9 data sets,
0.8 MB.

| Data set | What `read` returns | Size |
|---|---|---|
| `Scotch` | DataFrame: brands bought by 2,218 respondents | 2,218 × 21 |
| `bank` | dict: `choiceAtt` (conjoint choices), `demo` | 14,799 × 16; 946 × 4 |
| `camera` | list of 332 respondents: `y` (choices), `X` (design) | 16 choices, 80 × 10 each |
| `cheese` | DataFrame: weekly sliced-cheese sales by retailer | 5,555 × 4 |
| `customerSat` | DataFrame: survey answers on a 10-point scale | 1,811 × 10 |
| `detailing` | dict: `counts` (prescriptions, detailing), `demo` | 23,000 × 4; 1,000 × 4 |
| `margarine` | dict: `choicePrice` (purchases, prices), `demos` | 4,470 × 12; 516 × 8 |
| `orangeJuice` | dict: `yx` (store-level sales), `storedemo` | 106,139 × 19; 83 × 12 |
| `tuna` | DataFrame: weekly canned-tuna sales and prices | 338 × 30 |

R factors become pandas categoricals; integer columns use pandas' nullable
`Int32`.

## Original code

[`original/`](original/) holds bayesm 3.1-7 (GPL ≥ 2), 71 files: the 67 help
pages in `man/`, whose `\examples` sections run each model and describe each
data set, the package's two vignettes, `DESCRIPTION` and `NEWS.md`.

## Gaps

- The book has no chapter-by-chapter scripts: its code is the bayesm
  functions (`rhierMnlRwMixture`, `rmnpGibbs`, `rscaleUsage`, ...) and their
  examples.
- bayesm 3.1-7 is the release for the 2nd edition (2024). The README's
  catalogue lists the 1st edition (2005), whose examples were written for
  bayesm 2.x; `original/NEWS.md` lists what has changed since.
