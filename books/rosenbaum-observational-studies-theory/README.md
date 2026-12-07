# Rosenbaum, *An Introduction to the Theory of Observational Studies* — data and original code

<img src="cover.jpg" alt="Cover of An Introduction to the Theory of Observational Studies" width="180" align="right">

Paul R. Rosenbaum, *An Introduction to the Theory of Observational Studies*
(Springer Series in Statistics, 2025).
<https://link.springer.com/book/10.1007/978-3-031-90494-3>

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python itos_data.py      # downloads the data once into ~/.cache/itos-data
```

```python
from itos_data import read
df = read("bingeM")
```

The book's data are in the author's R package
[iTOS](https://cran.r-project.org/package=iTOS). The book also uses two other
packages of his, [weightedRank](https://cran.r-project.org/package=weightedRank)
and [tightenBlock](https://cran.r-project.org/package=tightenBlock), which carry
more of its data. [`itos_data.py`](itos_data.py) downloads the packages'
`data/*.rda` files from the CRAN mirror on GitHub, pinned to iTOS 1.0.3,
weightedRank 0.7.2 and tightenBlock 0.1.8, and reads them with `rdata` (no R
needed). Total download: about 0.5 MB.

| Data set | Package | Contents | Rows × cols |
|---|---|---|---|
| `aHDL` | iTOS | Alcohol and HDL cholesterol (NHANES 2013–2016, 406 matched sets of 4) | 1,624 × 11 |
| `binge` | iTOS | Binge drinking and high blood pressure, unmatched | 4,627 × 17 |
| `bingeM` | iTOS | The same, matched with two control groups (built from `binge` by `makematch()`) | 618 × 20 |
| `aBP` | weightedRank | Binge drinking and blood pressure | 621 × 13 |
| `aHDLe` | weightedRank | HDL cholesterol and light daily alcohol, 2013–2020 | 2,888 × 10 |
| `Peri24and15` | weightedRank | Periodontal disease and smoking in a mixed block design | 3,489 × 21 |
| `PeriND` | weightedRank | New designs for the periodontal disease and smoking study | 3,489 × 19 |
| `aHDLt` | tightenBlock | Alcohol and HDL cholesterol (tightenBlock's version) | 1,624 × 14 |

## Original code

[`original/`](original/) holds the three packages' R functions (`R/`) and help
pages (`man/`), 78 files in all. The book's analyses are the `\examples`
sections of the help pages, e.g. `iTOS/man/makematch.Rd`. GPL-2, the
packages' licence.

## Gaps

- The book's printed code and the package examples are not one-to-one; which
  example belongs to which section has to be read from the book.
- Matching (`makematch()`, from `rcbalance`) has no StatsPAI or Stata
  counterpart that reproduces the same matched sets, so a later replication
  will probably start from the matched data (`bingeM`, `aHDL`) rather than
  redo the matching.
