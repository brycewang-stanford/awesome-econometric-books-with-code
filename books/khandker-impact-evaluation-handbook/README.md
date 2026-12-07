# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* — data and original code

<img src="cover.jpg" alt="Cover of Handbook on Impact Evaluation" width="180" align="right">

Shahidur R. Khandker, Gayatri B. Koolwal and Hussain A. Samad, *Handbook on
Impact Evaluation: Quantitative Methods and Practices* (World Bank, 2010;
free PDF from the World Bank). <https://doi.org/10.1596/978-0-8213-8028-4>

**Status: groundwork only.** The exercise programs are in place; the data
must be fetched by hand (see below). The StatsPAI version of the exercises
and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python hie_data.py      # checks that the data files are in ~/.cache/hie-data
```

```python
from hie_data import read
df = read("hh_98")
```

Part 2 of the book works through Stata exercises on the Bangladesh
microcredit household panel (1991/92 and 1998/99). The World Bank's
Microdata Library publishes the data as study 436
(<https://microdata.worldbank.org/index.php/catalog/436>). The files are free,
but the download page first asks you to accept the Library's terms of use (no
redistribution, research use only, citation). [`hie_data.py`](hie_data.py)
therefore downloads nothing. To use it:

1. open <https://microdata.worldbank.org/index.php/catalog/436/get-microdata>
   and accept the terms;
2. put `hh_91.dta`, `hh_98.dta` and `hh_9198.dta` into `~/.cache/hie-data`
   (or the folder named by `$HIE_CACHE`).

`python hie_data.py` then lists them; it prints these steps while any file
is missing.

| Data set | Contents |
|---|---|
| `hh_91` | 1991/92 round |
| `hh_98` | 1998/99 round |
| `hh_9198` | both rounds as a panel (read by `dd.do`) |

## Original code

[`original/`](original/), 5 files: the exercise do-files `random.do`,
`psm.do`, `dd.do`, `iv.do` and `rd.do`, from the study's "related
materials" (open, no terms page). They expect the data in `..\data\` and
write logs to `..\log\`.

## Gaps

- The data are behind the Microdata Library's terms-of-use page and cannot
  be downloaded by the module or redistributed here. Their sizes and shapes
  are not recorded here for the same reason.
