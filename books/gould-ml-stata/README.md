# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata* — data and original code

<img src="cover.jpg" alt="Cover of Maximum Likelihood Estimation with Stata" width="180" align="right">

Jeffrey Pitblado, Brian Poi and William Gould, *Maximum Likelihood Estimation with Stata*
(5th ed., Stata Press, 2024). <https://www.stata-press.com/books/maximum-likelihood-estimation-stata/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python ml5_data.py      # downloads the data once into ~/.cache/ml5-data
```

```python
from ml5_data import read
df = read("donuts")
```

Stata Press publishes the book's files as one zip file on the support page,
<https://www.stata-press.com/data/ml5.html> (`ml5.zip`, the same files as `net get ml5_data`).
[`ml5_data.py`](ml5_data.py) downloads it and keeps the three data sets. Stata value labels are
not applied unless `read(name, labels=True)`.

| Data set | Rows × columns |
|---|---|
| `donuts` | 1,753 × 7 |
| `tablef7-1` | 90 × 9 |
| `tablef13-1wide` | 20 × 16 |

## Original code

[`original/`](original/): 86 files from `ml5.zip` — 76 ado-files (the likelihood evaluators
`mynormal*`, `myprobit*`, `myweibull*`, `mycox*`, `myrereg*`, `mysureg*`, ... and the estimation
commands built from them), 8 help files and 2 do-files.

## Gaps

Most of the book's examples use the data sets that ship with Stata (`sysuse`, `webuse`), named
only in the book's text. They are not listed in `ml5_data.py`; they can be downloaded from
<https://www.stata-press.com/data/r18/> once the examples are written.
