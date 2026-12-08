# ---- 8.1.3 Model
import polars as pl
import numpy as np
from marginaleffects import *
from statsmodels.formula.api import logit, ols
dat = get_dataset("lottery")
dat = dat.filter((pl.col('win_big') == 1) | (pl.col('win') == 0))
dat.head()

# ---- 8.1.3 Model
f = """
earnings_post_avg ~ win_big * (
  tickets + man + work + age + education + college + year + 
  earnings_pre_1 + earnings_pre_2 + earnings_pre_3)
"""
mod = ols(f, data=dat).fit()
mod.summary()

# ---- 8.1.4 Impute
d0 = dat.with_columns(pl.lit(0).alias('win_big'))
d1 = dat.with_columns(pl.lit(1).alias('win_big'))

# ---- 8.1.4 Impute
p0 = predictions(mod, newdata = d0)
p1 = predictions(mod, newdata = d1)

# ---- 8.1.4 Impute
dat[5, 'win_big']

# ---- 8.1.4 Impute
p0[5, 'estimate']

# ---- 8.1.4 Impute
p1[5, 'estimate']

# ---- 8.1.5 Compare
p0.select('estimate').mean()

# ---- 8.1.5 Compare
p1.select('estimate').mean()

# ---- 8.1.5 Compare
avg_predictions(mod, variables = "win_big", by = "win_big")

# ---- 8.1.5 Compare
avg_comparisons(mod, variables = "win_big")

# ---- 8.1.5 Compare
avg_comparisons(mod, variables = "win_big",
  newdata=dat.filter(pl.col('win_big') == 1))

# ---- 8.1.5 Compare
avg_comparisons(mod, variables = "win_big",
  newdata=dat.filter(pl.col('win_big') == 0))

# ---- 8.2 Conditional treatment effects: CATE
avg_comparisons(mod, variables="win_big", by="work")
