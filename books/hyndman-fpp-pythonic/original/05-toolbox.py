# ---- 5 The forecaster’s toolbox
import warnings
warnings.filterwarnings("ignore")
import os
os.environ["NIXTLA_ID_AS_COL"] = "true"
import numpy as np
np.set_printoptions(suppress=True)
np.random.seed(1)
import random
random.seed(1)
import pandas as pd
pd.set_option("max_colwidth", 100)
pd.set_option("display.precision", 3)
from utilsforecast.plotting import plot_series as plot_series_utils
import seaborn as sns
sns.set_style("whitegrid")
import matplotlib.pyplot as plt
plt.style.use("ggplot")
plt.rcParams.update({
    "figure.figsize": (8, 5),
    "figure.dpi": 100,
    "figure.constrained_layout.use": True,
    "font.size": 11.5,
    "axes.titlesize": 14,
    "axes.labelsize": 11.5,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
    "legend.fontsize": 9.5,
    "legend.title_fontsize": 11.5,
    "grid.alpha": 1.0,
})
import matplotlib as mpl
from cycler import cycler
mpl.rcParams['axes.prop_cycle'] = cycler(color=["#000000", "#000000"])
from fpppy.utils import plot_series

mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#2f2fff"], name="black_and_blue"),
    force=True,
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#D55E00"], name="black_and_orange"),
    force=True,
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#000000"], name="black"),
    force=True,
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#0072B2", "#D55E00"],
        name='black_and_2color',
    ),
    force=True
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#D55E00", "#0072B2", "#009E73"],
        name='black_and_3color',
    ),
    force=True
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#000000", "#D55E00", "#0072B2", "#009E73", "#CC79A7"],
        name='black_and_4color',
    ),
    force=True
)
mpl.colormaps.register(
    mpl.colors.ListedColormap(
        ["#D55E00", "#0072B2", "#009E73", "#CC79A7"],
        name='r_colors',
    ),
    force=True
)

# ---- 5 The forecaster’s toolbox
from functools import partial
from statsmodels.tsa.seasonal import STL
from statsmodels.graphics.tsaplots import plot_acf
from statsmodels.stats.diagnostic import acorr_ljungbox
from utilsforecast.evaluation import evaluate
from utilsforecast.feature_engineering import pipeline, trend
from utilsforecast.losses import rmse, mae, mape as _mape, mase, quantile_loss, mqloss
from statsforecast import StatsForecast
from statsforecast.models import (
    HistoricAverage,
    Naive,
    RandomWalkWithDrift,
    SeasonalNaive,
    SklearnModel,
)
from fpppy.models import LinearRegression

def mape(df, models, id_col = "unique_id", target_col = "y"):
    df_mape = _mape(df, models, id_col=id_col, target_col=target_col)
    df_mape.loc[:, df_mape.select_dtypes(include="number").columns] *= 100
    return df_mape

def quantile_score(df, models, q=0.5, id_col="unique_id", target_col="y"):
    df_qs = quantile_loss(df, models, q=q, id_col=id_col, target_col=target_col)
    df_qs.loc[:, df_qs.select_dtypes(include="number").columns] *= 2
    return df_qs

# ---- Data preparation (tidy)
gdp_df = (
    pd.read_csv("data/global_economy.csv", parse_dates=["ds"])
    [["unique_id", "ds", "GDP", "Population"]]
    .assign(
        GDP=lambda x: x["GDP"].interpolate(),
        Population=lambda x: x["Population"].interpolate(),
        y=lambda x: x["GDP"] / x["Population"],
    )
)

# ---- Plot the data (visualise)
plot_series(gdp_df, ids=["Sweden"],
    xlabel="Year [1Y]", ylabel="$US", title="GDP per capita for Sweden")

# ---- Define a model (specify)
SklearnModel(LinearRegression()).

# ---- Train the model (estimate)
sweden_df = (
    gdp_df
    .loc[lambda x: x["unique_id"] == "Sweden"]
    [["unique_id", "ds", "y"]]
)

# ---- Train the model (estimate)
train_features, valid_features = pipeline(
    sweden_df, features=[trend], freq="Y", h=3)

trend_model = SklearnModel(LinearRegression())
sf = StatsForecast(models=[trend_model], freq="Y")
sf.fit(df=train_features)

# ---- Produce forecasts (forecast)
fcasts = sf.predict(h=3, X_df=valid_features)

# We are using a LinearRegression wrapper that provides
# the following method for calculating prediction intervals
model = sf.fitted_[0][0].model_["model"]
fcasts = model.add_prediction_intervals(
    fcasts, valid_features.rename(columns={"trend": "x1"}))

# ---- Produce forecasts (forecast)
plot_series(sweden_df, fcasts, ids=["Sweden"], level=[80, 95],
    xlabel="Year", ylabel="$US", title="GDP per capita for Sweden",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- 5.2 Some simple forecasting methods
production_df = pd.read_csv("data/aus_production_formatted.csv",
  parse_dates=["ds"])
bricks_df = (
  production_df.loc[lambda x: (
    (x["unique_id"] == "Bricks") & (x["ds"].between("1970", "2004-12"))
  )].dropna()
)

# ---- Mean method
avg_method = HistoricAverage()
sf = StatsForecast(models=[avg_method], freq="QS")

# ---- Naïve method
naive_method = Naive()
sf = StatsForecast(models=[naive_method], freq="QS")

# ---- Seasonal Naïve method
seasonal_naive_method = SeasonalNaive(4)
sf = StatsForecast(models=[seasonal_naive_method], freq="QS")

# ---- Drift method
drift_method = RandomWalkWithDrift()
sf = StatsForecast(models=[drift_method], freq="QS")

# ---- Example: Australian quarterly beer production
beers_df = production_df.loc[
    lambda x: (x["unique_id"] == "Beer") & (x["ds"] >= "1992")
]
train = beers_df.loc[lambda x: x["ds"] < "2007"]
test = beers_df.loc[lambda x: x["ds"] >= "2007"]
avg_method = HistoricAverage()
naive_method = Naive()
seasonal_naive_method = SeasonalNaive(4)
sf = StatsForecast(
    models=[avg_method, naive_method, seasonal_naive_method],
    freq="QS",
)
sf.fit(train)
fcasts = sf.predict(h=14).assign(y=test["y"].to_numpy())
plot_series(train, fcasts,
    xlabel="Quarter", ylabel="Megalitres",
    title="Forecasts for quarterly beer production",
    palette="black_and_3color", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Google’s daily closing stock price
plt.rcParams["figure.figsize"] = (7, 4)
goog_df = (
  pd.read_csv("data/gafa_stock.csv", parse_dates=["ds"])
  .loc[lambda x: (
    (x["unique_id"] == "GOOG_Close") & x["ds"].between("2015", "2016-01-31")
  )]
)
train = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()
test = goog_df.loc[lambda x: x["ds"].dt.year == 2016].copy()

# Re-index based on trading days
train["ds"] = np.arange(len(train))
test["ds"] = len(train) + np.arange(len(test))

avg_method = HistoricAverage()
naive_method = Naive()
drift_method = RandomWalkWithDrift()
sf = StatsForecast(freq=1,
    models=[drift_method, avg_method, naive_method])
sf.fit(train)

fcasts = sf.predict(h=len(test)).assign(y=test["y"].to_numpy())
plot_series(train, fcasts,
    xlabel="day", ylabel="$US",
    title="Google daily closing stock prices (Jan 2015-Jan 2016)",
    palette="black_and_4color", rm_legend=False,
    legend_loc="outside lower center")

# ---- Residuals
train = beers_df.loc[lambda x: x["ds"] < "2007"]
test = beers_df.loc[lambda x: x["ds"] >= "2007"]

avg_method = HistoricAverage()
sf = StatsForecast(models=[avg_method], freq="QS")
sf.forecast(h=14, df=train, fitted=True)
fitted_values = sf.forecast_fitted_values()
df = train.assign(
    fitted=fitted_values["HistoricAverage"].to_numpy(),
    resid=lambda x: x["y"] - x["fitted"],
    innov=lambda x: x["y"] - x["fitted"],
)
df.head()

# ---- Example: Forecasting Google daily closing stock prices
train = goog_df.loc[lambda x: x["ds"].dt.year == 2015]
plot_series(train,
    xlabel="day [1]", ylabel="$US",
    title="Google daily closing stock prices in 2015")

# ---- Example: Forecasting Google daily closing stock prices
plt.rcParams["figure.figsize"] = (7, 3.6)
resid = train.assign(resid=lambda x: x["y"].diff())
plot_series(resid, target_col="resid",
    xlabel="day [1]", ylabel="$US",
    title="Residuals from the Naïve method")

# ---- Example: Forecasting Google daily closing stock prices
ax = resid["resid"].hist(bins=20)
ax.set(title="Histogram of residuals", ylabel="count")
plt.show()

# ---- Example: Forecasting Google daily closing stock prices
fig = plot_acf(resid["resid"][1:], zero=False, auto_ylims=True,
    bartlett_confint=False, title="Residuals from the Naïve method")
fig.axes[0].set(ylabel="acf")

# ---- Example: Forecasting Google daily closing stock prices
def plot_diagnostics(data):
    _, axes = plt.subplot_mosaic([["resid", "resid"], ["acf", "hist"]])
    ax = axes["resid"]
    ax.plot(data["ds"], data["resid"])
    ax.set(title="Innovation Residuals")
    ax = axes["acf"]
    plot_acf(data["resid"].dropna(),
        zero=False, bartlett_confint=False, auto_ylims=True, ax=ax)
    ax.set(title="ACF Plot", xlabel="lag[1]", ylabel="acf")
    ax = axes["hist"]
    ax.hist(data["resid"], bins=20)
    ax.set(title="Histogram", xlabel="resid", ylabel="count")

plt.rcParams["figure.figsize"] = (7, 5)
plot_diagnostics(resid)

# ---- Portmanteau tests for autocorrelation
resid_test = acorr_ljungbox(resid["resid"].dropna(), boxpierce=True)
resid_test

# ---- Portmanteau tests for autocorrelation
drift_method = RandomWalkWithDrift()
sf = StatsForecast(models=[drift_method], freq="B")
sf.fit(train)
fcasts = sf.forecast(h=10, df=train, fitted=True)
insample = sf.forecast_fitted_values().assign(
    resid=lambda x: x["y"] - x["RWD"]
)
insample.head()

# ---- Portmanteau tests for autocorrelation
resid_test = acorr_ljungbox(insample["resid"].dropna(), boxpierce=True)
resid_test

# ---- Benchmark methods
train = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()
train["ds"] = np.arange(len(train))
naive_method = Naive()
sf = StatsForecast(models=[naive_method], freq=1)
fcasts = sf.forecast(df=train, h=10, level=[80, 95])
fcasts

# ---- Benchmark methods
plt.rcParams["figure.figsize"] = (7, 4)
plot_series(train, fcasts, level=[80, 95],
    xlabel="day", ylabel="$US",
    title="Google daily closing stock price",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Prediction intervals from bootstrapped residuals
sf = StatsForecast(models = [Naive()], freq=1)
sf.forecast(h=30, df=train, fitted=True)
fitted = sf.forecast_fitted_values()
errors = (fitted["y"] - fitted["Naive"]).iloc[1:].to_numpy()
errors = errors - errors.mean()
last_obs = train["y"].iloc[-1]
def generate_sim_df(num_sims, h):
  steps = np.random.choice(errors, size=(num_sims, h))
  sims = last_obs + steps.cumsum(axis=1)
  return pd.DataFrame(sims.T, columns=[f"sim_{i}" for i in range(num_sims)])
sim_df = generate_sim_df(num_sims=5, h=30).assign(
    unique_id="GOOG_Close",
    ds=lambda x: train["ds"].max() + 1 + x.index,
)

# ---- Prediction intervals from bootstrapped residuals
plot_series(train, sim_df,
    models = ["sim_0", "sim_1", "sim_2", "sim_3", "sim_4"],
    xlabel="day", ylabel="$US",
    palette="black_and_4color", title="Google daily closing stock price",
)

# ---- Prediction intervals from bootstrapped residuals
raw_df = generate_sim_df(num_sims=5000, h=30)
sim_df = raw_df.assign(**{
    "unique_id": "GOOG_Close",
    "ds": train["ds"].max() + 1 + raw_df.index,
    "bootstrap": raw_df.mean(axis="columns"),
    "bootstrap-lo-95": raw_df.quantile(0.025, axis="columns"),
    "bootstrap-lo-80": raw_df.quantile(0.1, axis="columns"),
    "bootstrap-hi-80": raw_df.quantile(0.9, axis="columns"),
    "bootstrap-hi-95": raw_df.quantile(0.975, axis="columns"),
})

# ---- Prediction intervals from bootstrapped residuals
plot_series(
    train, sim_df, models=["bootstrap"], level=[80, 95],
    xlabel="day", ylabel="$US", rm_legend=False,
    palette="black_and_blue", title="Google daily closing stock price",
    legend_loc="outside lower center")

# ---- Bias adjustments
# Forecast on transformed series
egg_df = pd.read_csv("data/eggs.csv", parse_dates=["ds"])
egg_df_log = egg_df.assign(y=np.log(egg_df["y"]))
rwd_method = RandomWalkWithDrift()
sf = StatsForecast(models=[rwd_method], freq="Y")
sf.fit(egg_df_log)

# Find back-transformed values and apply bias correction
fcasts_log = sf.forecast(df=egg_df_log, h=50, level=[80, 95])
sigma_h = (fcasts_log["RWD-hi-80"] - fcasts_log["RWD-lo-80"]) / (2 * 1.28)
cols = ["RWD", "RWD-lo-80", "RWD-lo-95", "RWD-hi-80", "RWD-hi-95"]
fcasts = fcasts_log.assign(
    **{col: np.exp(fcasts_log[col]) for col in cols},
    **{"RWD-adjusted": np.exp(fcasts_log["RWD"]) * (1 + sigma_h**2 / 2)},
)

fig, ax = plt.subplots()
ax.plot(egg_df["ds"], egg_df["y"],
    color="black", label="Historical", linewidth=1)
ax.fill_between(fcasts["ds"], fcasts["RWD-lo-80"], fcasts["RWD-hi-80"],
    alpha=0.3, color="#B8BFFF", label="80% CI")
ax.plot(fcasts["ds"], fcasts["RWD"],
    color="blue", linestyle="--", label="Median forecast", linewidth=1)
ax.plot(fcasts["ds"], fcasts["RWD-adjusted"],
    color="blue", linestyle="-", label="Bias-adjusted mean", linewidth=1)
ax.set(
    title="Annual egg prices",
    xlabel="year",
    ylabel="$US (in cents adjusted for inflation)",
)
handles, labels = fig.axes[0].get_legend_handles_labels()
fig.legend(
    handles, labels, loc="center left", bbox_to_anchor=(1.02, 0.5),
    frameon=False, borderaxespad=0.0)
plt.show()

# ---- Example: Employment in the US retail sector
us_retail_employment_df = (
    pd.read_csv("data/us_employment.csv", parse_dates=["ds"])
    .loc[lambda x:
        (x["unique_id"] == "Retail Trade") & (x["ds"] >= "1990")
    ]
)

stl = STL(us_retail_employment_df["y"].to_numpy(), period=12, robust=True)
res = stl.fit()
train_df = us_retail_employment_df.assign(
    seasonal=res.seasonal,
    y_adjusted=lambda x: x["y"] - x["seasonal"],
)

naive_method = Naive()
sf = StatsForecast(models=[naive_method], freq="M")
adjusted_fcasts = sf.forecast(h=24, level=[80, 95],
    df=train_df, target_col="y_adjusted", fitted=True)
adjusted_fcasts_fitted = sf.forecast_fitted_values()

plot_series(train_df, adjusted_fcasts, target_col="y_adjusted",
    level=[80, 95], xlabel="Month", ylabel="Number of people",
    title="US retail employment", palette="black_and_blue",
    rm_legend=False, legend_loc="outside lower center")

# ---- Example: Employment in the US retail sector
seasonal_naive = SeasonalNaive(12, alias="Seasonal")
sf = StatsForecast(models=[seasonal_naive], freq="M")
seasonal_fcasts = sf.forecast(h=24, level=[80, 95], df=train_df,
    target_col="seasonal", fitted=True)

raw_fcasts = adjusted_fcasts.merge(seasonal_fcasts, on=["unique_id", "ds"])
fcasts = raw_fcasts.assign(**{
    "combined": lambda x: x["Naive"] + x["Seasonal"],
    "combined-lo-95": lambda x: x["Naive-lo-95"] + x["Seasonal-lo-95"],
    "combined-lo-80": lambda x: x["Naive-lo-80"] + x["Seasonal-lo-80"],
    "combined-hi-80": lambda x: x["Naive-hi-80"] + x["Seasonal-hi-80"],
    "combined-hi-95": lambda x: x["Naive-hi-95"] + x["Seasonal-hi-95"],
})

seasonal_fcasts_fitted = sf.forecast_fitted_values()
fitted = (
    adjusted_fcasts_fitted
    .merge(seasonal_fcasts_fitted, on=["unique_id", "ds"])
    .assign(combined=lambda x: x["Naive"] + x["Seasonal"])
    .merge(train_df, on=["unique_id", "ds"], how="right")
    .assign(resid=lambda x: x["y"] - x["combined"])
)

plot_series(
    train_df, fcasts, level=[80, 95],
    target_col="y", models=["combined"],
    xlabel="Month", ylabel="Number of people",
    title="US retail employment", palette="black_and_blue",
    rm_legend=False, legend_loc="outside lower center")

# ---- Example: Employment in the US retail sector
plot_diagnostics(fitted)

# ---- Functions to subset a time series
aus_production.loc[aus_production["ds"] >= "1995"]
aus_production.loc[lambda x: x["ds"] >= "1995"]

# ---- Functions to subset a time series
aus_production.query("ds >= '1995'")

# ---- Functions to subset a time series
df = pd.DataFrame({
    "ds": [2000, 2005, 2010, 2015, 2020, 2025],
    "y": [1, 1, 2, 3, 5, 8],
})
df

# ---- Functions to subset a time series
partial_df = df.iloc[2:]
display(partial_df)

# ---- Functions to subset a time series
display(partial_df.loc[2:])

# ---- Functions to subset a time series
display(partial_df.iloc[2:])

# ---- Functions to subset a time series
aus_production.iloc[-20:]

# ---- Functions to subset a time series
aus_production.head(5)
aus_production.tail(5)

# ---- Examples
train_df = beers_df.loc[lambda x: x["ds"].dt.year <= 2007]
test_df = beers_df.loc[lambda x: x["ds"].dt.year > 2007]

mean_method = HistoricAverage()
naive_method = Naive()
drift_method = RandomWalkWithDrift()
seasonal_naive = SeasonalNaive(4)

sf = StatsForecast(freq="QS",
    models=[drift_method, mean_method, naive_method, seasonal_naive])
preds = (
    sf.forecast(df=train_df, h=10)
    .assign(y=test_df["y"].to_numpy())
)

plot_series(train_df, preds,
    xlabel="Quarter", ylabel="Megalitres",
    title="Forecasts for quarterly beer production",
    palette="black_and_4color", rm_legend=False,
    legend_loc="outside lower center")

# ---- Examples
evaluation = evaluate(preds, train_df=train_df,
    metrics=[rmse, mae, mape, partial(mase, seasonality=4)])

labels = {
    "method": "Method",
    "rmse": "RMSE", "mae": "MAE",
    "mape": "MAPE", "mase": "MASE",
}
evaluation_transformed = (
    evaluation
    .drop(columns=["unique_id"]).set_index("metric")
    .rename_axis("", axis="rows").rename_axis("Method", axis="columns")
    .transpose().reset_index().rename(columns=labels)
)

# ---- Examples
train_df = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()
test_df = goog_df.loc[lambda x: x["ds"].dt.year == 2016].copy()
train_df["ds"] = np.arange(len(train_df["ds"]))
test_df["ds"] = len(train_df) + np.arange(len(test_df))

mean_method = HistoricAverage()
naive_method = Naive()
drift_method = RandomWalkWithDrift()

sf = StatsForecast(models=[drift_method, mean_method, naive_method], freq=1)
preds = (
    sf.forecast(df=train_df, h=len(test_df))
    .assign(y=test_df["y"].to_numpy())
)

plot_series(train_df, preds,
    xlabel="day", ylabel="$US",
    title="Google closing stock prices from Jan 2015",
    palette="black_and_3color",
    rm_legend=False,
    legend_loc="outside lower center")

# ---- Examples
evaluation = evaluate(preds, train_df=train_df,
    metrics=[rmse, mae, mape, partial(mase, seasonality=1)])

# ---- Quantile scores
train_df = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()
test_df = goog_df.loc[lambda x: x["ds"].dt.year == 2016].copy()
train_df["ds"] = np.arange(len(train_df["ds"]))
test_df["ds"] = len(train_df) + np.arange(len(test_df))

naive_model = Naive()

sf = StatsForecast(models=[naive_model], freq=1)
preds = (
    sf.forecast(h=19, level=[80], df=train_df)
    .assign(y=test_df["y"].to_numpy())
)

plot_series(train_df, preds, level=[80],
    xlabel="day", ylabel="$US",
    title="Google closing stock prices",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Quantile scores
evaluation = evaluate(preds.iloc[[0]], metrics=[quantile_score], level=[80])
labels = {
    "method": "Method",
    "quantile_score_q0.1": "Quantile score (q=0.1)",
    "quantile_score_q0.9": "Quantile score (q=0.9)",
}
evaluation_transformed = (
    evaluation
    .drop(columns=["unique_id"]).set_index("metric")
    .rename_axis("", axis="rows").rename_axis("Method", axis="columns")
    .transpose().reset_index().rename(columns=labels)
)

# ---- Winkler Score
def winkler_score(preds, model, alpha=0.2):
    pct = int(100 * (1 - alpha))
    lo = preds[f"{model}-lo-{pct}"]
    hi = preds[f"{model}-hi-{pct}"]
    y = preds["y"]
    return hi - lo + np.select(
        [(lo <= y) & (y <= hi), (y < lo), (y > hi)],
        [0, (2 / alpha) * (lo - y), (2 / alpha) * (y - hi)],
    )

winkler_score_df = pd.DataFrame({
    "Method": "Naive",
    "Winkler score": winkler_score(preds, "Naive"),
})
winkler_score_df.head(1)

# ---- Continuous Ranked Probability Score
train_df = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()
test_df = goog_df.loc[lambda x: x["ds"].dt.year == 2016].copy()
mean_method = HistoricAverage()
naive_method = Naive()
drift_method = RandomWalkWithDrift()
sf = StatsForecast(
    freq="B", models=[drift_method, naive_method, mean_method])

levels = list(np.round(np.arange(1, 1000) / 10, 1))
preds = (
    sf.forecast(df=train_df, h=len(test_df), level=levels)
    .assign(y=test_df["y"].to_numpy())
)

models = ["RWD", "HistoricAverage", "Naive"]
raw_crps_df = evaluate(
    df=preds, models=models, metrics=[mqloss], level=levels)
crps_series = 2 * raw_crps_df[models].iloc[0].rename_axis("Method")
crps_df = crps_series.rename("CRPS").reset_index()
crps_df

# ---- Scale-free comparisons using skill scores
naive_crps = crps_series.loc["Naive"]
crps_skill_df = crps_df.assign(
    skill_score=(naive_crps - crps_df["CRPS"]) / naive_crps)
crps_skill_df

# ---- 5.10 Time series cross-validation
goog_2015 = goog_df.loc[lambda x: x["ds"].dt.year == 2015].copy()

drift_method = RandomWalkWithDrift()
sf = StatsForecast(models=[drift_method], freq="B")
cv_df = sf.cross_validation(h=1, df=goog_2015, step_size=1, test_size=249)
cv_df.head()

# ---- Example: Forecast horizon accuracy with cross-validation
rmses = []
horizons = np.arange(1, 9)
for horizon in horizons:
    drift_model = RandomWalkWithDrift()
    sf = StatsForecast(models=[drift_model], freq="B")
    cv_df = sf.cross_validation(
        h=horizon, df=goog_2015, step_size=1, test_size=249)
    cv_evaluation = evaluate(cv_df, metrics=[rmse], models=["RWD"])
    rmses.append(cv_evaluation["RWD"].iloc[0])

fig, ax = plt.subplots()
ax.scatter(horizons, rmses)
ax.set(
    title="RMSE as a function of forecast horizon",
    xlabel="h",
    ylabel="RMSE",
)
plt.show()

# ---- 5.11 Exercises
# Extract data of interest
recent_production = aus_production.loc[
    lambda x: (x["ds"].dt.year >= 1992) & (x["unique_id"] == "Beer")
]
# Define and estimate a model
seasonal_naive = SeasonalNaive(4)
sf = StatsForecast(models=[seasonal_naive], freq="QS")
sf.fit(recent_production)
preds = sf.forecast(h=10, df=recent_production, fitted=True)
insample_preds = (
    sf.forecast_fitted_values()
    .assign(resid=lambda x: x["y"] - x["SeasonalNaive"])
)
# Look at the residuals
plot_diagnostics(insample_preds)
# Look at some forecasts
plot_series(recent_production, preds)

# ---- 5.11 Exercises
data = myseries.rename(
    columns={"Series ID": "unique_id", "Month": "ds", "Turnover": "y"}
)[["unique_id", "ds", "y"]]
train = data.loc[lambda x: x["ds"] < "2011"]
test = data.loc[lambda x: x["ds"] >= "2011"]

# ---- 5.11 Exercises
plot_series(train, test.rename(columns={"y": "test"}), models=["test"])

# ---- 5.11 Exercises
# Replace the following variables by their appropriate value
m = seasonal_period
freq = frequency_of_data

seasonal_naive = SeasonalNaive(m)
sf = StatsForecast(models=[seasonal_naive], freq=freq)
sf.fit(train)

# ---- 5.11 Exercises
sf.forecast(h=len(test), df=train, fitted=True)
insample = (
    sf.forecast_fitted_values()
    .assign(resid=lambda x: x["y"] - x["SeasonalNaive"])
)

plot_diagnostics(insample)

# ---- 5.11 Exercises
preds = sf.forecast(h=len(test), df=train, fitted=True)

# ---- 5.11 Exercises
preds["y"] = test["y"].values
evaluation = evaluate(preds, train_df=train,
    metrics=[rmse, mae, mape, partial(mase, seasonality=12)])
