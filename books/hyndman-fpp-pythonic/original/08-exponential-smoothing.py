# ---- 8 Exponential smoothing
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

# ---- 8 Exponential smoothing
from functools import partial

from IPython.display import display, Markdown, Image
from statsforecast import StatsForecast
from statsforecast.models import AutoETS
from utilsforecast.evaluation import evaluate
from utilsforecast.losses import rmse, mae, mape, mase

# ---- 8.1 Simple exponential smoothing
algeria_economy = pd.read_csv("data/algeria_exports.csv",
    parse_dates=["ds"])
plt.rcParams["figure.figsize"] = (8, 4.3)
plot_series(algeria_economy,
    xlabel="Year [1Y]", ylabel="% of GDP", title="Exports: Algeria")

# ---- Example: Algerian exports
sf = StatsForecast(freq="Y",
    models=[AutoETS(model="ANN", alias="SES")])

# ---- Example: Algerian exports
fc = sf.forecast(df=algeria_economy, h=5, level=[80, 95], fitted=True)
fc.head()

# ---- Example: Algerian exports
fitted_vals = sf.forecast_fitted_values()
fitted_vals.head()

# ---- Example: Algerian exports
# Save model fit(s)
sf.fit(algeria_economy)
# Save model fit(s) and return forecasts
fc = sf.fit_predict(df=algeria_economy, h=5, level=[80, 95])
params = sf.fitted_[0, 0].model_["fit"].x
alpha, level_0 = np.round(params, 4)

# ---- Example: Algerian exports
ses = AutoETS(model="ANN", alias="SES")
ses.fit(y=algeria_economy["y"].values)
params = ses.model_["fit"].x
alpha, level_0 = np.round(params, 4)
print("Optimal parameters:")
print("alpha:", alpha)
print("Initial level:", level_0)

# ---- Example: Algerian exports
fig = plot_series(algeria_economy, fc, level=[80, 95],
    xlabel="Year [1Y]", ylabel="% of GDP", title="Exports: Algeria",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")
fig.axes[0].plot("ds", "SES", data=fitted_vals, color="#D55E00")
fig

# ---- Example: Australian population
aus_economy = (
    pd.read_csv("data/aus_economy.csv", parse_dates=["ds"])
    .assign(y=lambda x: x["y"] / 1e6)
)
plot_series(aus_economy, xlabel="Year [1Y]", ylabel="Millions",
    title="Australian population")

# ---- Example: Australian population
sf = StatsForecast(models=[AutoETS(model="AAN", alias="Holt")], freq="A")
fc = sf.fit_predict(df=aus_economy, h=10)

# ---- Example: Australian population
holt = sf.fitted_[0, 0]
params = np.round(holt.model_["fit"].x, 4)
print("Optimal parameters:")
print("alpha:", params[0])
print("beta:", params[1])
print("Initial level:", params[2])
print("Initial trend:", params[3])

# ---- Example: Australian Population (continued)
sf = StatsForecast(
  models=[
    AutoETS(model="AAN", alias="Holt"),
    AutoETS(model="AAN", alias="Damped Holt's method",
      damped=True, phi=0.9),
  ],
  freq="Y",
)
fc = sf.forecast(df=aus_economy, h=15)

# ---- Example: Australian Population (continued)
plot_series(aus_economy, fc,
  xlabel="Year [1Y]", ylabel="Millions", title="Australian population",
  palette="black_and_2color", rm_legend=False,
  legend_loc="outside lower center")

# ---- Example: Internet usage
www_usage = pd.read_csv("data/www_usage.csv")
plot_series(www_usage, xlabel="Minute", ylabel="Number of users",
  title="Internet usage per minute")

# ---- Example: Internet usage
from utilsforecast.losses import mape as _mape
def mape(df, models, id_col = "unique_id", target_col = "y"):
    """MAPE scaled to percentage."""
    df_mape = _mape(df, models, id_col=id_col, target_col=target_col)
    df_mape.loc[:, df_mape.select_dtypes(include='number').columns] *= 100
    return df_mape

sf = StatsForecast(
    models=[
        AutoETS(model="ANN", alias="SES"),
        AutoETS(model="AAN", alias="Holt"),
        AutoETS(model="AAN", damped=True, phi=0.9, alias="Damped"),
    ],
    freq=1,
)
cv = sf.cross_validation(df=www_usage, h=1, n_windows=90, step_size=1)
result_df = evaluate(
    cv.drop("cutoff", axis=1),
    metrics=[rmse, mae, mape, partial(mase, seasonality=1)],
    train_df=www_usage,
)
(result_df.drop(columns="unique_id")
    .set_index("metric").T
    .rename(columns=str.upper))

# ---- Example: Internet usage
sf = StatsForecast(
    models=[AutoETS(model="AAN", damped=True, alias="Damped")],
    freq=1,
)
sf.fit(www_usage)
params = np.round(sf.fitted_[0, 0].model_["fit"].x, 4)
print("Optimal parameters:")
print("Damped alpha:", params[0])
print("Damped beta:", params[1])
print("Damped phi:", params[2])
print("Initial level:", params[3])
print("Initial trend:", params[4])

# ---- Example: Internet usage
level = [80, 95]
fc = sf.predict(h=10, level=level)
plot_series(www_usage, fc, level=level,
    xlabel="Minute", ylabel="Number of users",
    title="Internet usage per minute",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Domestic overnight trips in Australia
tourism = pd.read_csv("data/tourism.csv", parse_dates=["ds"])
aus_holidays = (
    tourism.loc[lambda x: x["Purpose"] == "Holiday"]
    .rename(columns={"Purpose": "unique_id"})
    .groupby(["unique_id", "ds"])
    ["y"].sum().div(1e3)
    .reset_index()
)
sf = StatsForecast(
    models=[
        AutoETS(season_length=4, model="AAA", alias="additive"),
        AutoETS(season_length=4, model="MAM", alias="multiplicative"),
    ],
    freq="QS",
)
fc = sf.forecast(df=aus_holidays, h=12, fitted=True)
plot_series(aus_holidays, fc,
    xlabel="Quarter", ylabel="Overnight trips (millions)",
    title="Australian domestic tourism",
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Domestic overnight trips in Australia
HoltWinters(season_length=4, error_type="A", alias="additive")
HoltWinters(season_length=4, error_type="M", alias="multiplicative")

# ---- Example: Domestic overnight trips in Australia
fitted_vals = sf.forecast_fitted_values()
evaluate(fitted_vals, metrics=[rmse])

# ---- Example: Domestic overnight trips in Australia
sf.fit(aus_holidays)
for model in sf.fitted_[0]:
    print(model)
    # parameters: [alpha, beta, gamma, phi, l0, (b0 if trend), s1, ..., sm]
    par = model.model_["par"]
    components = model.model_["components"]
    trendtype = components[1]
    alpha, beta, gamma = np.round(par[:3], 4)
    level_0 = np.round(par[4], 4)
    seasonal_start = 4 + 1 + (1 if trendtype != "N" else 0)
    seasonal = np.round(par[seasonal_start:], 4)
    print("  Optimal parameters:")
    print("  alpha:", alpha)
    print("  beta:", beta)
    print("  gamma:", gamma)
    print("  Initial level:", level_0)
    print("  Initial seasonal components:", seasonal)
    print("  Sum of seasonal components:", seasonal.sum())

# ---- Example: Domestic overnight trips in Australia
titles = [
    "ETS(A,A,A) decomposition\nAdditive Seasonality",
    "ETS(M,A,M) decomposition\nMultiplicative Seasonality",
]
states = ["Level", "Slope", "Season"]

fig, all_axes = plt.subplots(5, 2, figsize=(8, 8*14/12), sharex=True)
for (axes, title, model) in zip(all_axes.T, titles, sf.fitted_[0]):
    states = model.model_["states"]
    df = pd.DataFrame({
        "Trips": aus_holidays["y"].to_numpy(),
        "Level": states[:, 0][:-1],
        "Slope": states[:, 1][:-1],
        "Season": states[:, 2][:-1],
        "Residual": model.model_["residuals"],
        "Quarter": aus_holidays["ds"].to_numpy(),
    }).set_index("Quarter")
    for (ax, column) in zip(axes, df.columns):
        df[column].plot(ax=ax, ylabel=column)
    axes[0].set(title=title)

# ---- Example: Holt-Winters method with daily data
sth_cross_ped = (
    pd.read_csv("data/pedestrian.csv", parse_dates=["ds"])
    .loc[lambda x:
        (x["unique_id"] == "Southern Cross Station")
        & (x["ds"].between("2016-07", "2016-08-14"))
    ]
    .groupby(["unique_id", "ds"])
    ["y"].sum().div(1e3)
    .reset_index()
)
train = sth_cross_ped.loc[lambda x: x["ds"] < "2016-08"]
sf = StatsForecast(
    models=[AutoETS(season_length=7, model="MAM",
        damped=True, alias="HW Damped")],
    freq="D",
)
level = [80, 95]
fc = sf.forecast(df=train, h=14, level=level)
plot_series(sth_cross_ped, fc, level=level,
    xlabel="Date", ylabel="Pedestrians ('000)",
    title="Daily traffic: Southern Cross",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Domestic holiday tourist visitor nights in Australia
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS")
sf.fit(aus_holidays)
autoets = sf.fitted_[0, 0]
model = autoets.model_
model["method"]

# ---- Example: Domestic holiday tourist visitor nights in Australia
params = np.round(autoets.model_["fit"].x, 4)
print("Optimal parameters:")
print("alpha:", params[0])
print("gamma:", params[1])
print("Initial level for series:", params[2])
print("Initial seasonal components:", params[3:])

# ---- Example: Domestic holiday tourist visitor nights in Australia
states = model["states"]
df = pd.DataFrame({
    "Trips": aus_holidays["y"].to_numpy(),
    "Level": states[:, 0][:-1],
    "Season": states[:, 2][:-1],
    "Residual": model["residuals"],
    "Quarter": aus_holidays["ds"].to_numpy(),
}).set_index("Quarter")
fig, axes = plt.subplots(4, 1, figsize=(8, 9), sharex=True)
for (ax, column) in zip(axes, df.columns):
    df[column].plot(ax=ax, ylabel=column)
axes[0].set(title="ETS(M,N,M) components")
plt.show()

# ---- Example: Domestic holiday tourist visitor nights in Australia
df = pd.DataFrame({
    "Innovation residuals": autoets.model_["residuals"],
    "Regular residuals": autoets.model_["actual_residuals"],
    "Quarter": aus_holidays["ds"].to_numpy(),
}).set_index("Quarter")
fig, axes = plt.subplots(2, 1, sharex=True)
for (ax, column) in zip(axes, df.columns):
    df[column].plot(ax=ax, ylabel=column)
plt.show()

# ---- 8.7 Forecasting with ETS models
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS")
fc = sf.forecast(df=aus_holidays, h=8, level=[80, 95])
plot_series(aus_holidays, fc, level=[80, 95],
    xlabel="Quarter", ylabel="Overnight trips (millions)",
    title="Australian domestic tourism",
    palette="black_and_blue", rm_legend=False,
    legend_loc="outside lower center")
