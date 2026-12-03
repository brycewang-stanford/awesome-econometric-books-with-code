# ---- 13 Some practical forecasting issues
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

# ---- 13 Some practical forecasting issues
from functools import partial, reduce
from statsforecast import StatsForecast
from statsforecast.models import (
    AutoETS,
    MSTL,
    CrostonClassic,
    CrostonOptimized,
    CrostonSBA,
    AutoARIMA,
    ARIMA,
)
from utilsforecast.evaluation import evaluate
from utilsforecast.losses import rmse, mae, mape, mase
from utilsforecast.feature_engineering import trend, fourier, pipeline

# ---- Weekly data
barrels = pd.read_csv("data/us_gasoline.csv", parse_dates=["ds"])
sf = StatsForecast(
    models=[MSTL(season_length=52, trend_forecaster=AutoETS(model="ZZN"))],
    freq="W-MON",
)
level = [80, 95]
fc = sf.forecast(df=barrels, h=104, level=level)
plot_series(barrels, fc, level=[80, 95],
    xlabel="Week", ylabel="Millions of barrels per day",
    title="Weekly US gasoline production",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Weekly data
barrels_fourier, barrels_futr_fourier = pipeline(
    barrels,
    features=[partial(fourier, k=6, season_length=52)],
    freq="W-MON", h=2 * 52,
)
sf = StatsForecast(models=[AutoARIMA(seasonal=False)], freq="W-MON")
sf = sf.fit(barrels_fourier)
fc_fourier = sf.predict(h=2 * 52, X_df=barrels_futr_fourier, level=level)
plot_series(barrels_fourier, fc_fourier, level=level,
    xlabel="Week", ylabel="Millions of barrels per day",
    title="Weekly US gasoline production",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Pharmaceutical sales
j06 = (
    pd.read_csv("data/PBS_unparsed.csv", parse_dates=["Month"])
    .loc[lambda x: x["ATC2"] == "J06"]
    .groupby("Month")
    .agg({"Scripts": "sum"})
    .reset_index()
    .rename(columns={"Month": "ds", "Scripts": "y"})
    .assign(unique_id="J06")
)

plot_series(
    j06, xlabel="Month [1M]", ylabel="Number of scripts",
    title="Sales for immune sera and immunoglobulins")

# ---- Example: Pharmaceutical sales
sf = StatsForecast(
    models=[CrostonClassic(), CrostonOptimized(), CrostonSBA()],
    freq="MS",
)
fc = sf.forecast(df=j06, h=6)
fc

# ---- Positive forecasts
def transform_numeric(df, func, *args, **kwargs):
    """Apply func(columns, *args, **kwargs) to numeric columns."""
    numeric = df.select_dtypes(np.number)
    return df.assign(**func(numeric, *args, **kwargs))

egg_prices = pd.read_csv("data/eggs.csv", parse_dates=["ds"])
log_prices = transform_numeric(egg_prices, np.log)

sf = StatsForecast(
    models=[AutoETS(season_length=1, model="ZAZ")],
    freq="Y",
)
level = [80, 95]
fc = (
    sf.forecast(df=log_prices, h=50, level=level)
    .pipe(transform_numeric, np.exp)
)

# ---- Positive forecasts
plot_series(egg_prices, fc, level=level,
    xlabel="year", ylabel="$US (in cents adjusted for inflation)",
    title="Annual egg prices", palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Forecasts constrained to an interval
def scaled_logit(x, lower=0, upper=1):
    return np.log((x - lower) / (upper - x))

def inv_scaled_logit(x, lower=0, upper=1):
    exp_x = np.exp(x)
    return (upper - lower) * exp_x / (1 + exp_x) + lower

# ---- Forecasts constrained to an interval
scale = {"lower": 50, "upper": 400}
scaled_logit_prices = transform_numeric(egg_prices, scaled_logit, **scale)

sf = StatsForecast(
    models=[AutoETS(season_length=1, model="ZAZ")],
    freq="Y",
)
fc = (
    sf.forecast(df=scaled_logit_prices, h=50, level=level)
    .pipe(transform_numeric, inv_scaled_logit, **scale)
)
plot_series(egg_prices, fc, level=level,
    xlabel="year", ylabel="$US (in cents adjusted for inflation)",
    title="Annual egg prices", palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- 13.4 Forecast combinations
auscafe = (
    pd.read_csv("data/aus_retail.csv", parse_dates=["Month"])
    .loc[lambda x: x["Industry"].str.contains("Takeaway")]
    .assign(unique_id="auscafe")
    .groupby(["unique_id", "Month"], as_index=False)
    .agg({"Turnover": "sum"})
    .rename(columns={"Turnover": "y", "Month": "ds"})
)

train = auscafe.loc[lambda x: x["ds"] < "2014"]
validation = auscafe.loc[lambda x: x["ds"].between("2014", "2015-12")]
test = auscafe.loc[lambda x: x["ds"] >= "2016"]

log_train = transform_numeric(train, np.log)
log_validation = transform_numeric(validation, np.log)

sf = StatsForecast(
    models=[
        AutoETS(season_length=12),
        MSTL(season_length=12),
        AutoARIMA(season_length=12),
    ],
    freq="MS",
)
level = [80, 95]
fc = (
    sf.forecast(df=log_train, h=60, level=level, fitted=True)
    .pipe(transform_numeric, np.exp)
)

# ---- 13.4 Forecast combinations
model_names = ["AutoETS", "MSTL", "AutoARIMA"]
fc_comb = fc.assign(Combination=fc[model_names].mean(axis="columns"))
auscafe_2009 = auscafe.loc[lambda x: x["ds"] >= "2009"]
plot_series(auscafe_2009, fc_comb,
    xlabel="Month", ylabel="$ billion",
    title="Australian monthly expenditure on eating out",
    palette="black_and_4color", rm_legend=False,
    legend_loc="outside lower center")

# ---- 13.4 Forecast combinations
evaluation = (
    evaluate(
        fc_comb.merge(test[["unique_id", "ds", "y"]]),
        metrics=[rmse, mae, mape, partial(mase, seasonality=1)],
        train_df=train,
    )
    .drop(columns="unique_id")
    .sort_values("metric")
    .assign(metric=lambda x: x["metric"].str.upper())
    .set_index("metric").rename_axis("")
    .transpose()
    .rename_axis("Method").reset_index()
    .assign(MAPE=lambda x: 100 * x["MAPE"])
)

# ---- Forecast combination distributions
# Calculate Combination residuals in the validation set
model_names = ["AutoETS", "MSTL", "AutoARIMA"]
fc_val = (
    sf.forecast(df=log_train, h=24)
    .pipe(transform_numeric, np.exp)
    .assign(Combination=lambda x: x[model_names].mean(axis="columns"))
    .merge(validation[["unique_id", "ds", "y"]])
)
residuals = fc_val["y"] - fc_val["Combination"]

# Forecast into test window and compute prediction intervals
log_input_df = pd.concat([log_train, log_validation])
level = [80, 90]
fc_cp = (
    sf.forecast(df=log_input_df, h=36, level=level)
    .pipe(transform_numeric, np.exp)
    .assign(Combination=lambda x: x[model_names].mean(axis="columns"))
)
quantiles = {"lo-90": 0.05, "lo-80": 0.1, "hi-80": 0.9, "hi-90": 0.95}
fc_cp = fc_cp.assign(**{
    f"Combination-{suffix}":
        fc_cp["Combination"] + residuals.quantile(quantile)
    for (suffix, quantile) in quantiles.items()
})

# ---- Forecast combination distributions
plot_series(auscafe_2009, fc_cp, models=["Combination"], level=level,
    xlabel="Month", ylabel="$ billion",
    title="Australian monthly expenditure on eating out",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Forecast combination distributions
def winkler_score(preds, model, alpha=0.2):
    pct = int(100 * (1 - alpha))
    lo = preds[f"{model}-lo-{pct}"]
    hi = preds[f"{model}-hi-{pct}"]
    y = preds["y"]
    return hi - lo + np.select(
        [(lo <= y) & (y <= hi), (y < lo), (y > hi)],
        [0, (2 / alpha) * (lo - y), (2 / alpha) * (y - hi)],
    )

res = fc_cp.merge(test, on=["unique_id", "ds"])
alphas = {"80": 0.2, "90": 0.1}
results = []
for model in ["Combination", *model_names]:
    scores = {
        key: winkler_score(res, model, alpha).mean()
        for (key, alpha) in alphas.items()
    }
    results.append({"Model": model, **scores})
winkler_evaluation = pd.DataFrame(results)
winkler_evaluation

# ---- 13.5 Backcasting
backcasts = auscafe.assign(y=auscafe["y"].to_numpy()[::-1])
t_start, t_end = backcasts["ds"].agg(["min", "max"])
sf = StatsForecast(models=[AutoETS(season_length=12)], freq="MS")
fc = (
    sf.forecast(df=backcasts, h=15, level=[80, 95])
    .assign(ds=lambda x: t_start - (x["ds"] - t_end))
    .sort_values("ds")
)

auscafe_pre_1990 = auscafe.loc[lambda x: x["ds"] < "1990"]

# ---- 13.5 Backcasting
plot_series(auscafe_pre_1990, fc, level=[80, 95],
    xlabel="Month", ylabel="$ (billions)",
    title="Backcasts of Australian food expenditure",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Outliers
tourism = (
    pd.read_csv("data/tourism.csv", parse_dates=["ds"])
    .loc[lambda x: (x["Region"] == "Adelaide Hills")
        & (x["Purpose"] == "Visiting")
    ]
    .assign(unique_id="trips")
    .reset_index(drop=True)
    [["unique_id", "ds", "y"]]
)
plot_series(tourism,
  xlabel="Quarter [1Q]", ylabel="Number of trips",
  title="Quarterly overnight trips to Adelaide Hills")

# ---- Outliers
sf = StatsForecast(
    models=[MSTL(season_length=4, stl_kwargs={"robust": True})],
    freq="QS",
)
sf = sf.fit(tourism)
dcmp = sf.fitted_[0, 0].model_.assign(ds=tourism["ds"])
fig, axes = plt.subplots(3, sharex=True)
for (ax, column) in zip(axes, ["data", "trend", "remainder"]):
    sns.lineplot(data=dcmp, x="ds", y=column, ax=ax, color="k")
axes[0].set_title("Trips = trend + remainder", loc="left")
axes[-1].set(xlabel="Quarter")
fig.suptitle("STL decomposition")
plt.show()

# ---- Outliers
q1 = dcmp["remainder"].quantile(0.25)
q3 = dcmp["remainder"].quantile(0.75)
iqr = q3 - q1
outliers = dcmp.loc[~dcmp["remainder"].between(q1 - 3*iqr, q3 + 3*iqr)]
outliers

# ---- Missing values
tourism_cleaned = tourism.assign(
    y=lambda x: x["y"].where(~x["y"].isin(outliers["data"])).interpolate(),
)

# ---- Missing values
plot_series(
    tourism_cleaned, xlabel="Quarter [1Q]", ylabel="Number of trips",
    title="Quarterly overnight trips to Adelaide Hills")
