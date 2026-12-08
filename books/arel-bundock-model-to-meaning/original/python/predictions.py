# ---- 5.1 Quantity
import polars as pl
import numpy as np
from marginaleffects import *
from plotnine import *
from scipy.stats import norm
from statsmodels.formula.api import logit, ols

dat = get_dataset("thornton")
dat = dat.drop_nulls(subset = ["incentive"])
mod = logit("outcome ~ incentive + agecat",
  data=dat.to_pandas()).fit()

# ---- 5.1 Quantity
b = mod.params 
print(b)

# ---- 5.1 Quantity
linpred_treatment_younger = b.iloc[0] + b.iloc[3] * 1 + \
  b.iloc[1] * 1 + b.iloc[2] * 0
print(linpred_treatment_younger)

# ---- 5.1 Quantity
linpred_control_older = b.iloc[0] + b.iloc[3] * 0 + \
  b.iloc[1] * 0 + b.iloc[2] * 1
print(linpred_control_older)

# ---- 5.1 Quantity
logistic = lambda x: 1 / (1 + np.exp(-x))
logistic(linpred_treatment_younger)

# ---- 5.1 Quantity
logistic(linpred_control_older)

# ---- 5.1 Quantity
grid = pl.DataFrame({
    "agecat": ["18 to 35", ">35"],
    "incentive": [1, 0]
})
grid

# ---- 5.1 Quantity
predictions(mod, newdata = grid)

# ---- 5.1 Quantity
predictions(mod, newdata=grid)

# ---- 5.2 Predictors
mod = logit("outcome ~ incentive + agecat + distance",
  data=dat.to_pandas()).fit()

# ---- 5.2.1 Empirical grid
p = predictions(mod)
p

# ---- 5.2.1 Empirical grid
p.shape

# ---- 5.2.1 Empirical grid
p.columns

# ---- 5.2.1 Empirical grid
p[:4, "estimate"]

# ---- 5.2.2 Interesting grid
datagrid(agecat = "18 to 35", incentive = [0,1], model = mod)

# ---- 5.2.2 Interesting grid
p = predictions(mod,
  newdata=datagrid(agecat = "18 to 35", incentive = [0,1]))
p

# ---- 5.2.2 Interesting grid
predictions(mod,
  newdata=datagrid(
    distance = 2,
    agecat = dat["agecat"].unique(),
    incentive = dat["incentive"].max()))

# ---- 5.2.3 Representative grid
predictions(mod, newdata="mean")

# ---- 5.2.4 Balanced grid
# predictions(mod, 
#   newdata = datagrid(
#     agecat = dat["agecat"].unique(), 
#     incentive = dat["incentive"].unique(), 
#     distance = dat["distance"].mean()))

predictions(mod, newdata = "balanced")

# ---- 5.2.5 Counterfactual grid
p = predictions(mod, variables = {"incentive": [0, 1]})
p.shape

# ---- 5.2.5 Counterfactual grid
p = pl.DataFrame({
    "Control": p.filter(pl.col("incentive") == 0)["estimate"],
    "Treatment": p.filter(pl.col("incentive") == 1)["estimate"]
})
plot = (
  ggplot(p, aes(x="Control", y="Treatment")) +
  geom_point() +
  geom_abline(
    intercept=0, slope=1, linetype="--", color="grey") +
  labs(
    x="Pr(outcome=1) when incentive = 0",
    y="Pr(outcome=1) when incentive = 1") +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_minimal()
)
plot.show()

# ---- 5.3 Aggregation
p = predictions(mod)
p["estimate"].mean()

# ---- 5.3 Aggregation
avg_predictions(mod)

# ---- 5.3 Aggregation
p = avg_predictions(mod, by="agecat")
p

# ---- 5.3 Aggregation
p = avg_predictions(mod, newdata="balanced", by="agecat")
p

# ---- 5.3 Aggregation
dat["incentive"].value_counts()

# ---- 5.3 Aggregation
avg_predictions(mod, by="incentive")

# ---- 5.3 Aggregation
avg_predictions(mod,
  variables={"incentive": [0, 1]},
  by="incentive")

# ---- 5.3 Aggregation
p0 = predictions(mod, newdata = dat.with_columns(pl.lit(0).alias("incentive")))
p0["estimate"].mean()

# ---- 5.3 Aggregation
p1 = predictions(mod, newdata = dat.with_columns(pl.lit(1).alias("incentive")))
p1["estimate"].mean()

# ---- 5.5.1 Null hypothesis tests
p = avg_predictions(mod, by = "agecat")
p

# ---- 5.5.1 Null hypothesis tests
p["estimate"][2]-p["estimate"][1]

# ---- 5.5.1 Null hypothesis tests
avg_predictions(mod, by="agecat", hypothesis = "b2 - b1 = 0")

# ---- 5.5.1 Null hypothesis tests
avg_predictions(mod, by="agecat",
  hypothesis = "difference ~ sequential")

# ---- 5.5.1 Null hypothesis tests
avg_predictions(mod, by="agecat",
  hypothesis = "difference ~ reference")

# ---- 5.5.1 Null hypothesis tests
avg_predictions(mod, by=["incentive","agecat"])

# ---- 5.5.1 Null hypothesis tests
p = avg_predictions(mod, by=["incentive","agecat"],
  hypothesis = "difference ~ sequential | incentive")
p

# ---- 5.5.2 Equivalence tests
avg_predictions(mod, by="agecat")

# ---- 5.5.2 Equivalence tests
avg_predictions(mod,
  by="agecat",
  hypothesis = "b2 - b0 = 0")

# ---- 5.5.2 Equivalence tests
avg_predictions(mod,
    by="agecat",
    hypothesis="b2 - b0 = 0",
    equivalence=[-0.1, 0.1])

# ---- 5.6.1 Unit predictions
p = predictions(mod)

p = p.with_columns(pl.col("incentive").cast(pl.Utf8))

( 
  ggplot(p, aes(x="estimate", fill="incentive")) + 
  geom_histogram() + \
  labs(x="Pr(outcome=1) when incentive = 0")
).show()

# ---- 5.6.1 Unit predictions
(
  ggplot(p, aes(x="estimate", colour="incentive")) + 
  geom_line(stat='ecdf')
).show()

# ---- 5.6.2 Marginal predictions
avg_predictions(mod, by="incentive")

# ---- 5.6.2 Marginal predictions
plot_predictions(mod, by="incentive").show()

# ---- 5.6.2 Marginal predictions
plot_predictions(mod, by=["incentive", "agecat"]).show()

# ---- 5.6.2 Marginal predictions
plot_predictions(mod, by="incentive",
  newdata = "balanced", draw = False)

# ---- 5.6.3 Conditional predictions
plot_predictions(mod,
  condition={"distance" : None, "agecat" : ">35", "incentive" : 0 }
).show()

# ---- 5.6.4 Customization
plot_predictions(mod, by="incentive", draw = False)
