# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Appendix A — Getting data into Stata (and into pandas)
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Appendix A. The author's do-file is
# [`original/appendixa.do`](original/appendixa.do); the Stata reference run
# is [`stata/ch11.do`](stata/ch11.do). The parity tool needs a chapter
# number, so the results are numbered `ex11_1`, `ex11_2`, ... (11 for
# Appendix A).
#
# `infile` reads free-format text (blank-separated, strings in quotes when
# they contain blanks), `import delimited` a tab-separated file, and `infix`
# / `infile using` a fixed-column file through a dictionary. `infile` stores
# numbers as floats unless told otherwise.

# %%
import re
import shlex

import numpy as np
import pandas as pd
from bm_data import fetch
from bmfit import f32, scalars, summ

# %%
def infile(path, names, strings=()):
    """Stata's free-format ``infile varlist using file``: whitespace-separated
    fields, double quotes around strings with blanks; numbers as floats."""
    rows = [shlex.split(line) for line in open(path) if line.strip()]
    d = pd.DataFrame(rows, columns=names)
    for c in names:
        if c not in strings:
            d[c] = f32(pd.to_numeric(d[c]))
    return d


# Stata: infile str2 state members prop potential using appa_1.txt
a1 = infile(fetch("appa_1.txt"), ["state", "members", "prop", "potential"], strings=["state"])
print(a1)
ex11_1 = summ(a1, ["members", "prop", "potential"])

# %%
cols = ["state", "members", "prop", "potential", "state_name", "key"]
a2 = infile(fetch("appa_2.txt"), cols, strings=["state", "state_name"])
ex11_2 = summ(a2, ["members", "prop", "potential", "key"])
# appa_3.txt has "New Hampshire" in quotes
print(open(fetch("appa_3.txt")).read())
a3 = infile(fetch("appa_3.txt"), cols, strings=["state", "state_name"])
print(a3)
ex11_3 = summ(a3, ["members", "prop", "potential", "key"])
ex11_3_nh = scalars(len=len(a3.loc[3, "state_name"]))

# %%
# Stata: import delimited using appa_4.txt  (tab-delimited, header row)
a4 = pd.read_csv(fetch("appa_4.txt"), sep="\t")
a4.columns = a4.columns.str.strip()
a4["state_name"] = a4["state_name"].str.strip()
for c in ["members", "prop"]:
    a4[c] = f32(a4[c])
print(a4)
ex11_4 = summ(a4, ["members", "prop", "potential", "key"])
ex11_4_nh = scalars(len=len(a4.loc[3, "state_name"]))

# %% [markdown]
# ## Fixed-column data with a dictionary
#
# The `infix` dictionary gives the columns of each variable; the `infile`
# dictionary their start columns and widths. Both become `pd.read_fwf`
# column specifications.

# %%
dct = open(fetch("09289-infix.dct")).read()
spec = re.findall(r"int\s+(v\d+)\s+(\d+)(?:-(\d+))?", dct)
names = [s[0] for s in spec]
colspecs = [(int(a) - 1, int(b or a)) for _, a, b in spec]
raw = fetch("09289-0001-data.txt")
# Stata: infix using 09289-infix.dct  (the dictionary reads only the first record of each case)
fw = pd.read_fwf(raw, colspecs=colspecs, names=names, header=None, dtype=float)
print(fw.head())
V = ["v1", "v4", "v5", "v6", "v7", "v8", "v9", "v10", "v13", "v14", "v15", "v17", "v19", "v20", "v21"]
ex11_5 = summ(fw, V)

# %%
dct2 = open(fetch("09289-0001-data.dct")).read()
spec2 = re.findall(r"_column\((\d+)\)\s+int\s+(V\d+)\s+(?::V\d+\s+)?%(\d+)f", dct2)
fw2 = pd.read_fwf(raw, colspecs=[(int(c) - 1, int(c) - 1 + int(w)) for c, _, w in spec2],
                  names=[n for _, n, _ in spec2], header=None, dtype=float)
ex11_6 = summ(fw2, [v.upper() for v in V])
assert np.allclose(fw.to_numpy(), fw2.to_numpy(), equal_nan=True)
