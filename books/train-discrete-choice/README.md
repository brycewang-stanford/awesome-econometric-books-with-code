# Train, *Discrete Choice Methods with Simulation* — data and original code

<img src="cover.jpg" alt="Cover of Discrete Choice Methods with Simulation" width="180" align="right">

Kenneth E. Train, *Discrete Choice Methods with Simulation* (2nd ed.,
Cambridge University Press, 2009). The chapters are free to read at
<https://eml.berkeley.edu/books/choice2.html>.

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python dcm_data.py      # downloads the data once into ~/.cache/dcm-data
```

```python
from dcm_data import read
vehicle = read("vehicle")       # one row per alternative per choice situation
heating = read("Heating")
```

The book prints no data. Its data come from two places, both downloaded by
[`dcm_data.py`](dcm_data.py) (5 data sets, 0.4 MB):

| Data set | Source | Used for | Rows × cols |
|---|---|---|---|
| `vehicle` | `data.txt` in Train's Matlab archives `train_mxlmsl_06.zip` and `train_mxlhb_06.zip` ([page](https://eml.berkeley.edu/Software/abstracts/train1006mxlmsl.html)) | mixed logit by MSL (Ch. 6, 10) and by hierarchical Bayes (Ch. 12): stated-preference choice among 3 vehicles | 4,452 × 11 |
| `Heating` | R package mlogit 2.0-0 | Exercise 1, multinomial logit | 900 × 21 |
| `HC` | mlogit | Exercise 2, nested logit | 250 × 18 |
| `Electricity` | mlogit | Exercise 3, mixed logit | 4,308 × 26 |
| `Mode` | mlogit | Exercise 4, multinomial probit | 453 × 9 |

`vehicle` is the matrix `XMAT` of Train's code; its columns are named after
the comments in `mxlmsl.m` (person, choice situation, chosen, −price,
−operating cost, range, electric, gas, hybrid, high performance, medium or
high performance). The mlogit data are read from the package's `.rda` files
with the `rdata` package (from the CRAN mirror
<https://github.com/cran/mlogit>, release 2.0-0), in the wide format the
exercises start from.

## Original code

[`original/`](original/) holds 31 files:

- `mxlmsl/`: Train's Matlab code for mixed logit by maximum simulated
  likelihood, with his `ReadMe.txt` and `myrunKT.out`, the output of his own
  run.
- `mxlhb/`: the same for mixed logit by hierarchical Bayes.
- `mlogit/`: Train's four exercises for the book, written up in R by Train
  and Yves Croissant in the package mlogit (Quarto sources and the extracted
  R code; GPL ≥ 2).

## Gaps

- Only the mixed logit (MSL and hierarchical Bayes) has code from the author.
  Train's third Matlab archive, mixed logit with a flexible mixing
  distribution (`flexcodes.zip`), belongs to a 2016 paper, not to the book,
  and is left out.
- The other chapters (logit, GEV, probit, EM algorithms, endogeneity) have
  no published code or data beyond the four exercises.
- The Matlab code needs the Optimization Toolbox; it is kept to be read, not
  run.
