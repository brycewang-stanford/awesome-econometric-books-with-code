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
# # Chapter 20 — Series Regression
#
# Hansen, *Econometrics*, Chapter 20: class size and test scores in Israel
# (Angrist and Lavy 1999), instrumented with Maimonides' rule, with linear
# and polynomial effects. The do-file [`stata/ch20.do`](stata/ch20.do) runs
# the author's `chapter20.do`; [`parity/PARITY.md`](parity/PARITY.md) compares
# the two.
#
# Original code for this chapter: [`chapter20.do`](original/chapter20.do) and
# the figure programs [`figure20_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import nl

al = read_data("AL1999")
al["z"] = f32(al.enrollment / np.floor(1 + (al.enrollment - 1) / 40))
al["z1"] = f32(al.z / 40)
al["z2"] = f32(al.z1 ** 2)
al["z3"] = f32(al.z1 ** 3)
al["c1"] = f32(al.classize / 40)
al["c2"] = f32(al.c1 ** 2)
al["c3"] = f32(al.c1 ** 3)
al["d1"] = f32(al.disadvantaged / 14)
al["d2"] = f32(al.d1 ** 2)
al["d3"] = f32(al.d1 ** 3)
al["zd1"] = f32(al.z1 * al.d1)
al["cd"] = f32(al.classize * al.disadvantaged)
al["cd1"] = f32(al.c1 * al.d1)
al["fourth"] = (al.grade == 4).astype(float)

# %% [markdown]
# ```stata
# ivregress 2sls avgverb (classize cd = z zd1) disadvantaged fourth enrollment, cluster(schlcode)
# ivregress 2sls avgverb (c1 c2 c3 cd1 = z1 z2 z3 zd1) d1 d2 d3 fourth enrollment, cluster(schlcode)
# ```

# %%
sec20_27_linear = sp.iv("avgverb ~ disadvantaged + fourth + enrollment + (classize + cd ~ z + zd1)",
                        data=al, cluster="schlcode", small=False)
series = sp.iv("avgverb ~ d1 + d2 + d3 + fourth + enrollment + (c1 + c2 + c3 + cd1 ~ z1 + z2 + z3 + zd1)",
               data=al, cluster="schlcode", small=False)
sec20_27_series = series
print(series.summary())
sec20_27_wald = sp.test(series, ["c1 = 0", "c2 = 0", "c3 = 0", "cd1 = 0"])["chi2"]
sec20_27_effect = nl(sp.nlcom(series, "c1/2 + c2*3/4 + c3*7/8 + cd1/2"))
print(sec20_27_effect.params)
