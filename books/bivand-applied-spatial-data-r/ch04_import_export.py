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
# # Chapter 4 — Spatial Data Import and Export (the one estimate)
#
# Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R*
# (2nd ed., 2013), Chapter 4 is about reading and writing spatial data. Its
# one statistic is the standardised mortality ratio of lip cancer in the 56
# Scottish districts (Clayton and Kaldor 1987), joined to the district
# boundaries before it is mapped. Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# | Book (R) | Python | Stata 18 |
# |---|---|---|
# | `probmap(O, E)$relRisk / 100` | `O / E` | `generate smr = O / E` |
# | `probmap(O, E)$pmap` = `ppois(O, E)` | `scipy.stats.poisson.cdf` | `poisson(E, O)` |
#
# StatsPAI has no disease-mapping function (`probmap`, the SMR), so this
# chapter is NumPy and SciPy against Stata: a check of the data, not of
# StatsPAI.
#
# **Not covered:** the Poisson–Gamma empirical Bayes smooth
# `DCluster::empbaysmooth` (no StatsPAI function, and no R run to check a
# reimplementation against); the import and export of vector and raster
# formats (GDAL/OGR, KML, GRASS), which is the chapter's subject.
#
# Original code for this chapter: [`die.R`](original/die.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import stats

from asdar_data import read
from asdarfit import nums, to_stata

scot = read("die/scotland.dat")
scot.columns = ["District", "Observed", "Expected", "PcAFF", "Latitude", "Longitude"]   # die.R:248
to_stata(scot, "scotland")
scot.head()

# %% [markdown]
# ## SMR and the Poisson probability map (die.R:319–322)

# %%
O, E = scot["Observed"].to_numpy(), scot["Expected"].to_numpy()
smr = O / E
pmap = stats.poisson.cdf(O, E)
ex4_1_smr = nums(mean=smr.mean(), min=smr.min(), max=smr.max(), sumsq=(smr ** 2).sum(),
                 smr1=smr[0], smr2=smr[1], smr3=smr[2])
ex4_1_pmap = nums(sum=pmap.sum(), min=pmap.min(), max=pmap.max(), n_lt05=(pmap < 0.05).sum(),
                  n_gt95=(pmap > 0.95).sum(), p1=pmap[0], p2=pmap[1], p3=pmap[2])
pd.concat({"SMR": ex4_1_smr.params, "pmap": ex4_1_pmap.params})

# %%
PARITY_NOTES = {}
