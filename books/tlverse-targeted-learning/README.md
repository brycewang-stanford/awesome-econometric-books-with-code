# van der Laan et al., *Targeted Learning in R* — data and original code

<img src="cover.jpg" alt="Title card for Targeted Learning in R" width="180" align="right">

Mark van der Laan, Jeremy Coyle, Nima Hejazi, Ivana Malenica, Rachael
Phillips and Alan Hubbard, *Targeted Learning in R: Causal Data Science with
the tlverse Software Ecosystem* (online draft).
Free online: <https://tlverse.org/tlverse-handbook/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python tlv_data.py       # downloads the data once into ~/.cache/tlv-data
```

```python
from tlv_data import read
df = read("washb_data")
```

The handbook reads its data from several places. [`tlv_data.py`](tlv_data.py)
downloads each file at a pinned commit; the R package data (sl3,
tmle3mopttx) are taken at the commits in the handbook's `renv.lock` and read
with `rdata` (no R needed). Total download: about 2.4 MB.

| Data set | Source | Used in | Rows × cols |
|---|---|---|---|
| `washb_data` | [tlverse/tlverse-data](https://github.com/tlverse/tlverse-data) | WASH Benefits Bangladesh trial, Ch. 3, 5–7, 9, 10 | 4,695 × 28 |
| `AirPassengers` | R's `datasets`, via [Rdatasets](https://github.com/vincentarelbundock/Rdatasets) | Ch. 5, time-series cross-validation | 144 × 2 |
| `chspred` | [benkeser/sllecture](https://github.com/benkeser/sllecture) | Ch. 6 exercises (Cardiovascular Health Study) | 4,590 × 28 |
| `cpp` | R package sl3 1.4.5 | Ch. 7 exercise (Collaborative Perinatal Project) | 1,912 × 33 |
| `data_bin` | R package tmle3mopttx 1.0.0 | Ch. 8, simulated, binary treatment | 1,000 × 5 |
| `data_cat_realistic` | R package tmle3mopttx 1.0.0 | Ch. 8, simulated, categorical treatment | 1,000 × 6 |
| `veteran` | [tlverse/deming2019-workshop](https://github.com/tlverse/deming2019-workshop) | draft survival chapter, not in the online book | 137 × 9 |
| `NHEFS` | the handbook's `data/` folder | no chapter reads it | 1,629 × 64 |

## Original code

[`original/`](original/), 26 files: the handbook's R Markdown source (one
`.Rmd` per chapter) and `R_code/`, the R code of each chapter extracted from
it, from [tlverse/tlverse-handbook](https://github.com/tlverse/tlverse-handbook)
at commit `2931693`. `11-tmle3survival.Rmd` is a draft that the online book
leaves out. CC BY 4.0.

## Gaps

- The book's estimators are Super Learner ensembles and TMLE (sl3, tmle3,
  tmle3mopttx, tmle3shift, tmle3mediate). Stata has no TMLE in its base
  commands, and the ensembles' cross-validation splits are random, so a parity
  check needs fixed folds exported from Python, or community commands
  (`eltmle`, `pystacked`), which this repository has not used before.
