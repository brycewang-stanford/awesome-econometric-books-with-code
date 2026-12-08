# ---- 4 Hypothesis and equivalence tests
import polars as pl
import numpy as np
from marginaleffects import *
from plotnine import *
from scipy.stats import norm
from statsmodels.formula.api import logit, ols

dat = get_dataset("thornton")
dat.head(6)

# ---- 4 Hypothesis and equivalence tests
mod = ols("outcome ~ agecat - 1",
  data=dat.to_pandas()).fit()
mod.params

# ---- 4 Hypothesis and equivalence tests
dat.group_by("agecat").agg(pl.col("outcome").mean())

# ---- 4 Hypothesis and equivalence tests
mod = ols("outcome ~ agecat - 1", data=dat.to_pandas()).fit()
mod.params

# ---- 4 Hypothesis and equivalence tests
dat.group_by("agecat").agg(pl.col("outcome").mean())

# ---- 4.1 Null hypothesis
mod.summary()

# ---- 4.1.1 Choice of null hypothesis
hypotheses(mod, hypothesis=0.5)

# ---- 4.1.1 Choice of null hypothesis
hypotheses(mod, hypothesis = 0.5)

# ---- 4.1.1 Choice of null hypothesis
b = mod.params.iloc[0]
se = np.sqrt(np.diag(mod.cov_params()))[0]
z = (b - 0.5) / se
(norm.cdf(-np.abs(z))) * 2

# ---- 4.1.2 Linear and non-linear hypothesis tests
h_py = hypotheses(mod, hypothesis = "b2 - b0 = 0")
{
    "estimate": f"{h_py['estimate'][0]:.3f}",
    "p.value": f"{h_py['p_value'][0]:.3f}",
}

# ---- 4.1.2 Linear and non-linear hypothesis tests
h_py

# ---- 4.1.2 Linear and non-linear hypothesis tests
hypotheses(mod, hypothesis = "b2 / b0 = 1")

# ---- 4.1.2 Linear and non-linear hypothesis tests
import numpy as np
hypotheses(mod, hypothesis = "b1**2 * np.exp(b0) = 0")
hypotheses(mod, hypothesis = "b0 - (b1 * b2) = 2")

# ---- 4.1.2 Linear and non-linear hypothesis tests
hypotheses(mod, hypothesis = "difference ~ reference")

# ---- 4.1.2 Linear and non-linear hypothesis tests
hypotheses(mod, hypothesis = "ratio ~ sequential")

# ---- 4.2 Equivalence
hypotheses(mod, hypothesis = "b2 - b1 = 0")

# ---- 4.2 Equivalence
h = hypotheses(mod,
  hypothesis="b2 - b1 = 0",
  equivalence=[-0.05, 0.05])
h
