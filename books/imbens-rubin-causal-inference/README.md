# Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences* — data and original code

<img src="cover.jpg" alt="Cover of Causal Inference for Statistics, Social, and Biomedical Sciences" width="180" align="right">

Guido W. Imbens and Donald B. Rubin, *Causal Inference for Statistics,
Social, and Biomedical Sciences: An Introduction* (Cambridge University
Press, 2015). <https://doi.org/10.1017/CBO9781139025751>

**Status: groundwork only.** The open data and code for the book are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python ir_data.py      # downloads the data once into ~/.cache/ir-data
```

```python
from ir_data import read
df = read("STAR_Imbens_Rubin_Chap9")
```

The authors publish no data or code for the book. [`ir_data.py`](ir_data.py)
takes the data from two open sources, into `~/.cache/ir-data` (or
`$IR_CACHE`):

- Kentaro Matsuura's reproductions of the book's model-based chapters,
  [MatsuuraKentaro/reproducing_references](https://github.com/MatsuuraKentaro/reproducing_references/tree/main/Imbens_and_Rubin_2015)
  (fixed commit `98b8b3b`): CSV files he built from the book for chapters 8,
  9, 10 and 25.
- Rajeev Dehejia's copies of Lalonde's NSW data
  (<https://users.nber.org/~rdehejia/nswdata2.html>, CC BY-NC 2.0): the
  experimental sample and the CPS and PSID comparison groups, behind the
  book's observational Lalonde examples. The book's own extracts may differ
  from these in details.

| Data set | Chapter | Rows × cols |
|---|---|---|
| `nsw_dw` | 8: NSW job-training experiment, Dehejia-Wahba sample (Matsuura) | 445 × 11 |
| `STAR_Imbens_Rubin_Chap9` | 9: Project STAR, classes within schools (Matsuura) | 68 × 4 |
| `CTW_Imbens_Rubin_Chap10` | 10: Electric Company paired experiment (Matsuura) | 16 × 4 |
| `flu` | 25: influenza-vaccine encouragement experiment (Matsuura) | 2,891 × 7 |
| `dehejia_nsw_dw` | Lalonde NSW experimental sample (Dehejia) | 445 × 11 |
| `dehejia_cps_controls` | Lalonde CPS comparison group (Dehejia) | 15,992 × 11 |
| `dehejia_psid_controls` | Lalonde PSID comparison group (Dehejia) | 2,490 × 11 |

## Original code

[`original/`](original/), 16 files: Matsuura's R drivers and Stan models
for the model-based analyses of chapters 8, 9, 10 and 25 (and his result
summary for chapter 25). They reproduce only those four chapters.

## Gaps

- No code or data from the authors. The data of the other chapters are not
  openly published (for instance the Imbens–Rubin–Sacerdote lottery data and
  the Reinisch et al. barbiturate data); small tables printed in the book
  would have to be typed in.
- The Lalonde files are Dehejia's versions, not the book's extracts.
