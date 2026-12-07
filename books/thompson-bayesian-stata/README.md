# Thompson, *Bayesian Analysis with Stata* — data and original code

<img src="cover.jpg" alt="Cover of Bayesian Analysis with Stata" width="180" align="right">

John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014).
<https://www.stata-press.com/books/bayesian-analysis-with-stata/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bas_data.py      # downloads the data once into ~/.cache/bas-data
```

```python
from bas_data import read
df = read("polyp")
```

Stata Press publishes the book's do-files, data and the author's packages as one zip file on the
support page, <https://www.stata-press.com/data/bas.html> (`bas.zip`).
[`bas_data.py`](bas_data.py) downloads it and keeps its `data/` folder. `dudongs.txt` (Chapter 8)
is in WinBUGS list format; `read("dudongs")` returns its vectors `x` and `Y` as columns. Stata
value labels are not applied unless `read(name, labels=True)`.

| Data set | Rows × columns |
|---|---|
| `asthma` | 1,037 × 7 |
| `betablocker` | 22 × 4 |
| `betablocker_mcmc` | 5,000 × 24 |
| `broomrape` | 21 × 4 |
| `diabetes` | 442 × 11 |
| `dudongs` | 27 × 2 |
| `gene` | 4,360 × 13 |
| `hungarian_all` | 294 × 80 |
| `jaw` | 20 × 9 |
| `larynx` | 432 × 8 |
| `oman` | 438 × 15 |
| `polyp` | 20 × 3 |
| `salm` | 18 × 2 |
| `salmplus` | 18 × 4 |
| `shoulder` | 24 × 2 |
| `swiss` | 123 × 3 |

## Original code

[`original/bas/`](original/bas/): 78 files — the do-files of Chapters 1–12 (`do/`), the
author's packages `wbs` (WinBUGS/OpenBUGS link), `gbs` (Gibbs samplers), `mhs`
(Metropolis–Hastings samplers), `mcmc` (summaries and convergence) and `wbmod` (`ado/`), and
the set-up files (`additions/`).

## Gaps

The book predates Stata's own `bayes` commands (Stata 14+): its examples run the author's Mata
samplers or WinBUGS/OpenBUGS. Data sets under `temp/` in the do-files are MCMC output written by
earlier steps, not downloads.
