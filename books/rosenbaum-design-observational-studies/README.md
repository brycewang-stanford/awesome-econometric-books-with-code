# Rosenbaum, *Design of Observational Studies* — data and original code

<img src="cover.jpg" alt="Cover of Design of Observational Studies" width="180" align="right">

Paul R. Rosenbaum, *Design of Observational Studies* (2nd ed., Springer
Series in Statistics, 2020).
<https://link.springer.com/book/10.1007/978-3-030-46405-9>

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python dos_data.py       # downloads the data once into ~/.cache/dos-data
```

```python
from dos_data import read
df = read("NSW")
```

The data are in the author's R package
[DOS2](https://cran.r-project.org/package=DOS2), "Design of Observational
Studies, Companion to the Second Edition". [`dos_data.py`](dos_data.py)
downloads its `data/*.rda` files from the CRAN mirror on GitHub, pinned to
version 0.5.2, and reads them with `rdata` (no R needed). Total download:
about 0.2 MB.

| Data set | Contents | Rows × cols |
|---|---|---|
| `NSW` | National Supported Work randomized experiment | 370 × 11 |
| `angristlavy` | Class size and academic performance: Maimonides' rule | 172 × 9 |
| `antineoplastic` | Biomonitoring of workers exposed to antineoplastic drugs | 59 × 9 |
| `costa` | Welding and DNA-protein crosslinks | 47 × 6 |
| `dynarski` | A natural experiment concerning subsidized college education | 2,820 × 10 |
| `frontseat` | Safety belts in vehicle crashes | 17,014 × 7 |
| `hcyst` | Homocysteine and smoking | 1,644 × 13 |
| `lead` | Lead in children | 33 × 6 |
| `periodontal` | Smoking and periodontal disease | 882 × 12 |
| `pinto` | Welding and DNA-protein crosslinks | 44 × 7 |
| `schoket` | DNA damage in aluminum production workers | 25 × 9 |
| `tannery` | DNA damage among tannery workers | 30 × 4 |
| `teeth` | Smoking and periodontal disease | 882 × 5 |
| `werfel` | Welding fumes and DNA damage | 39 × 6 |

## Original code

[`original/`](original/) holds the package's R functions (`R/`: sensitivity
analyses `senWilcox`, `senU`, matching helpers, `planScheffe`, ...) and its
help pages (`man/`), 38 files. The `\examples` sections of the help pages run
the book's examples on the data above. GPL-2, the package's licence.

## Gaps

- Rosenbaum's sensitivity analyses (`senWilcox`, `senU`, `cohere`) have no
  Stata command; a later replication can check the point estimates and
  randomization tests against Stata and the sensitivity bounds against R.
