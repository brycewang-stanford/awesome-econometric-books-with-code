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
# # Chapter 4 — Expressing causal questions as DAGs
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 4,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# Most of the chapter draws DAGs (`ggdag`) and finds their adjustment sets
# (`dagitty`); those are diagrams. The estimates: does listening to a comedy
# podcast before an exam change the score? Data are simulated from the DAG
# (podcast ← mood, humor, prepared; exam ← mood, prepared; no effect of the
# podcast), and the podcast coefficient is estimated without adjustment, with
# the adjustment set {mood, prepared}, and with {prepared} only (the set of a
# DAG that leaves out mood). `ggdag::simulate_data` draws a linear Gaussian
# model with path coefficients uniform on (−0.6, 0.6); NumPy does the same
# here (different draws from the book's) and the do-file reads the data.
#
# Original code for this chapter:
# [`04-dags.qmd`](original/chapters/04-dags.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## Simulated data and three models
#
# ```stata
# regress exam podcast
# regress exam podcast mood prepared
# regress exam podcast prepared
# ```

# %%
rng = np.random.default_rng(10)
n = 500
b = dict(zip(["mood_p", "humor_p", "prep_p", "mood_e", "prep_e"], rng.uniform(-0.6, 0.6, 5)))
mood, humor, prepared = rng.standard_normal((3, n))
podcast = b["mood_p"] * mood + b["humor_p"] * humor + b["prep_p"] * prepared + rng.standard_normal(n)
exam = b["mood_e"] * mood + b["prep_e"] * prepared + rng.standard_normal(n)
sim = pd.DataFrame({"mood": mood, "humor": humor, "prepared": prepared, "podcast": podcast, "exam": exam})
sim = (sim - sim.mean()) / sim.std()
sim.to_csv(sim_path("ch04_podcast"), index=False, float_format="%.17g")
ex4_1 = sp.regress("exam ~ podcast", data=sim)
ex4_2 = sp.regress("exam ~ podcast + mood + prepared", data=sim)
ex4_3 = sp.regress("exam ~ podcast + prepared", data=sim)
for m in (ex4_1, ex4_2, ex4_3):
    print(round(m.params["podcast"], 3), m.conf_int().loc["podcast"].round(3).tolist())
