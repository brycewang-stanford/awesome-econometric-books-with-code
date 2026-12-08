# ---- 3.2 Predictors
import numpy as np
import polars as pl
from marginaleffects import *

rng = np.random.default_rng(seed=48103)
N = 10
dat = pl.DataFrame({
  "Num": rng.normal(loc = 0, scale = 1, size = N),
  "Bin": rng.binomial(n = 1, p = 0.5, size = N),
  "Cat": rng.choice(["A","B","C"], size = N)
})

# ---- 3.2.1 Empirical grid
dat

# ---- 3.2.2 Interesting grid
datagrid(Bin=[0,1], newdata = dat)

# ---- 3.2.2 Interesting grid
datagrid(
  Num=[dat["Num"].max(), dat["Num"].min()], 
  Bin=dat["Bin"].mean(),
  Cat=dat["Cat"].unique(),
  newdata = dat)

# ---- 3.2.3 Representative grid
datagrid(grid_type = "mean_or_mode", newdata = dat)

# ---- 3.2.4 Balanced grid
datagrid(grid_type = "balanced", newdata = dat)

# ---- 3.2.5 Counterfactual grid
g = datagrid(
  Bin=[0,1],
  grid_type = "counterfactual",
  newdata = dat
)
g.shape

# ---- 3.2.5 Counterfactual grid
g.filter(pl.col("rowidcf")<3)
