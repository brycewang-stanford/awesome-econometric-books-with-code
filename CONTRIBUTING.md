# Contributing

Thanks for helping. There are two ways to contribute: add a book to the list,
or add StatsPAI code for a book.

## Add a book to the list

Open a pull request that adds one row to the right table in both `README.md` (Chinese, the default)
and `README_EN.md` (English). A book
qualifies if it is an econometrics textbook (or a closely related applied
statistics text) whose official or companion code is in Python, R or Stata.
Link the free online edition when one exists, otherwise the publisher's page,
and link the official code repository.

## Add StatsPAI code for a book

For the 43 books whose data and original code are already in place, start
with [`PORTING.md`](PORTING.md): step-by-step instructions, the queue of
books, and a plan for each book in `books/<slug>/PORTING.md`.

Each book lives in `books/<book-slug>/` and follows the same layout:

```text
books/<book-slug>/
├── README.md              chapter index, Stata/R → StatsPAI command map, parity status
├── chNN_<topic>.py        one script per chapter (jupytext percent format)
├── notebooks/             executed notebooks built from the scripts
├── stata/chNN.do          the same examples in Stata (the reference run)
├── original/              the book's own code, downloaded by tools/fetch_original.py
└── parity/
    ├── stata_results/     what the do-files export (committed, so CI needs no Stata)
    └── PARITY.md          StatsPAI vs Stata, example by example
```

### Chapter scripts

- One `# %% [markdown]` cell per example: `## Example X.Y — title`, then the
  Stata command it replaces.
- Use `import statspai as sp` and the book's own data.
- Store each estimate in a variable named after the example: `ex2_3`,
  `ex8_4_bp`, `sec2_6_origin`. `tools/compare.py` collects every variable
  that matches `^(ex|sec)\d+_\d+…` and compares it with Stata:
  - a fitted model: coefficients, standard errors and N, term by term;
  - a test result or a `lincom` dict: its `statistic` (export `r(F)`,
    `r(chi2)` or `r(t)` from Stata); store `lincom(...)["estimate"]` in its
    own variable to compare the estimate (`r(estimate)`);
  - a plain number: one scalar.
- List regressors in the same order as the Stata command (terms are matched
  by position; the constant is matched separately).
- If a number cannot match Stata for a documented reason (a different default
  definition, a random draw), explain it in
  `PARITY_NOTES = {"ex8_4": "..."}`. Never tune code to force a match.

### Stata do-files

```stata
version 18
clear all
adopath + "../../../tools/stata"
parity_open ch08
bcuse hprice1, clear nodesc
regress price lotsize sqrft bdrms
pex ex8_4                      // coefficients, SEs, N
estat hettest, rhs iid
psc ex8_4_bp r(chi2)           // one scalar
parity_close
```

### Check and build

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
# 1. run the do-files in Stata (from the stata/ folder)
# 2. compare
.venv/bin/python tools/compare.py books/<book-slug>            # all chapters, rewrites PARITY.md
.venv/bin/python tools/compare.py books/<book-slug> ch08 ch09  # selected chapters, prints only
# 3. build the notebooks
.venv/bin/python tools/build_notebooks.py books/<book-slug>
```

### The book's own code

Add the book to `BOOKS` in `tools/fetch_original.py` with the sources of its
original code (a GitHub repository, a zip, a web page) and run
`.venv/bin/python tools/fetch_original.py books/<book-slug>`. The code lands in
`original/` with a `README.md` that names the sources and the licence; commit
the folder. Only code and the authors' read-me files are kept, no data.

End the first markdown cell of each chapter script with a line that links the
files of `original/` the chapter follows, for example

```python
# Original code for this chapter: [`SW_4E_ch4.do`](original/ch04/SW_4E_ch4.do)
# ([sources and licence](original/README.md)).
```

Link a folder when the chapter uses all of it, and a line range
(`original/LMMwR.R#L47-L269`) when the book's code is one long file.
`tools/build_notebooks.py` rewrites the links for the notebooks, which sit one
folder down.

A pull request should leave `PARITY.md` with no ❌. If StatsPAI gets a number
wrong, open an issue at
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI/issues) with a
minimal reproduction and mark the example ❌ with a note until it is fixed.
