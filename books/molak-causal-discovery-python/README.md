# Molak, *Causal Inference and Discovery in Python* — data and original code

<img src="cover.jpg" alt="Cover of Causal Inference and Discovery in Python" width="180" align="right">

Aleksander Molak, *Causal Inference and Discovery in Python: Unlock the
secrets of modern causal machine learning with DoWhy, EconML, PyTorch and
more* (Packt, 2023).
<https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python>

**Status: groundwork only.** The book's data and the publisher's notebooks
are in place; the StatsPAI version of its examples and the check against
Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python cidp_data.py      # downloads the data once into ~/.cache/cidp-data
```

```python
from cidp_data import read, label_mapping
df = read("hillstrom_clean")
codes = label_mapping()          # {"control": 0, "womans_email": 1, "mens_email": 2}
```

[`cidp_data.py`](cidp_data.py) downloads the `data/` folder of the
publisher's repository, pinned to commit `6955808`. Total download: about
7.8 MB. Chapters 1–8, 13 and 14 simulate their data in the notebooks; only
Chapters 9–11 read files.

| Data set | Used in | Rows × cols |
|---|---|---|
| `ch_01_drug_data` | Ch. 9 (the Simpson's paradox table of Ch. 1) | 4 × 5 |
| `ml_earnings` | Ch. 9, meta-learners | 200 × 3 |
| `ml_earnings_interaction_train` | Ch. 9–10 | 5,000 × 4 |
| `ml_earnings_interaction_test` | Ch. 9–10 | 100 × 4 |
| `hillstrom_clean` | Ch. 9–10, Hillstrom e-mail marketing experiment | 64,000 × 15 |
| `hillstrom_original` | raw Hillstrom data | 64,000 × 12 |
| `manga` | raw input of `manga_processed` | 221 × 9 |
| `manga_processed` | Ch. 11.1, causal inference with text (CausalBert) | 221 × 5 |
| `gt_social_media_data` | Ch. 11.2, synthetic control (CausalPy) | 181 × 5 |
| `data_11_{no,with}_interaction_{train,test}` | made by `Extras_01__DGPs.ipynb`; no chapter reads them | 1,800 / 200 × 22 |

Also in the folder: `hillstrom_clean_label_mapping.json` (via
`label_mapping()`) and `shpitser_thesis1.grapl`, a causal graph no notebook
reads (via `path()`).

## Original code

[`original/`](original/), 23 files (6.6 MB, mostly notebook outputs): the
publisher's notebooks for Chapters 1–11, 13 and 14 (Chapter 11 has two;
Chapters 12 and 15 have none), saved with their outputs; the extra and
errata notebooks; the CausalBert model code of Chapter 11; and the conda
environment files. MIT.

## Gaps

- Much of the book is about causal discovery (PC, GES, LiNGAM, NOTEARS via
  gCastle and causal-learn) and deep-learning estimators (CausalBert); these
  have no Stata counterpart, so a Stata parity check is only possible for the
  regression-style estimators of Chapters 9–10 (S/T/X-learners, DR and DML
  with linear models).
