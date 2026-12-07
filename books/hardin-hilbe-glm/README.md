# Hardin and Hilbe, *Generalized Linear Models and Extensions* — data and original code

<img src="cover.jpg" alt="Cover of Generalized Linear Models and Extensions" width="180" align="right">

James W. Hardin and Joseph M. Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
Stata Press, 2018). <https://www.stata-press.com/books/generalized-linear-models-and-extensions/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python glm4_data.py      # downloads the data once into ~/.cache/glm4-data
```

```python
from glm4_data import read
df = read("medpar")
```

Stata Press publishes the book's data sets and do-files as one zip file on the support page,
<https://www.stata-press.com/data/glmext4.html> (`glme4.zip`, the files of `net get glme4`).
[`glm4_data.py`](glm4_data.py) downloads it and keeps the 19 data sets and `beta.txt` (read as a
tab-separated table). The do-files also load four of Stata's own example data sets (`auto`,
`cancer`, `oxygen`, `ships`); they come from Stata Press's copy for Stata 18,
<https://www.stata-press.com/data/r18/>. Stata value labels are not applied unless
`read(name, labels=True)`.

| Data set | Rows × columns |
|---|---|
| `accident` | 90 × 3 |
| `azdrg112` | 1,798 × 9 |
| `beta` | 315 × 14 |
| `claims` | 128 × 8 |
| `corrcounts` | 1,000 × 16 |
| `doll` | 10 × 9 |
| `edreligion` | 601 × 5 |
| `eec` | 16 × 11 |
| `heart` | 5,153 × 11 |
| `heart01` | 5,388 × 12 |
| `lbw` | 189 × 14 |
| `medpar` | 1,495 × 10 |
| `medpar1` | 3,676 × 3 |
| `medparc` | 1,495 × 12 |
| `rwm1984` | 3,874 × 15 |
| `rwm5panel` | 8,000 × 17 |
| `tbl19-2` | 840 × 7 |
| `titanic_altered` | 12 × 8 |
| `titanicgrp` | 12 × 5 |
| `warsaw` | 25 × 3 |
| `auto` | 74 × 12 |
| `cancer` | 48 × 8 |
| `oxygen` | 12 × 4 |
| `ships` | 40 × 9 |

## Original code

[`original/`](original/): the 18 do-files of `glme4.zip`, one per topic (`glm.do`, `logit.do`,
`poisson.do`, `negbin.do`, `ordered.do`, `bayes.do`, ...), and `rcal.c`.

## Gaps

None known. Data sets that the do-files create on the fly (`kmax`, `sim_data`) are generated, not
downloaded.
