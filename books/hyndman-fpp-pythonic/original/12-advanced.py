# ---- 12 Advanced forecasting methods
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

# ---- 12 Advanced forecasting methods
from functools import partial, reduce

import statsmodels.api as sm
from matplotlib.ticker import MaxNLocator
from prophet import Prophet
from statsforecast import StatsForecast
from statsforecast.adapters.prophet import AutoARIMAProphet
from statsforecast.models import MSTL, AutoETS, AutoARIMA, ARIMA
from statsmodels.graphics.tsaplots import plot_acf
from statsmodels.tsa.api import VAR
from utilsforecast.evaluation import evaluate
from utilsforecast.feature_engineering import trend, fourier, pipeline
from utilsforecast.losses import rmse, mae, mape, mase
from utilsforecast.preprocessing import fill_gaps

# ---- 12.1 Complex seasonality
bank_calls = (
    pd.read_csv("data/bank_calls.csv", parse_dates=["ds"])
    .loc[lambda x: x["y"] > 0]
)
bank_calls_5min = fill_gaps(bank_calls, freq="5min")
fig, ax = plt.subplots(figsize=(8, 3))
plot_series(
    bank_calls_5min,
    xlabel="DateTime [5m]", ylabel="Calls",
    title="Five-minute call volume to bank",
    ax=ax,
)

# ---- 12.1 Complex seasonality
df = bank_calls_5min.loc[lambda x: x["ds"] <= "2003-03-29"]
fig, ax = plt.subplots(figsize=(8, 3))
plot_series(df, xlabel="DateTime [5m]", ylabel="Calls",
    title="Five-minute call volume to bank over 4 weeks",
    ax=ax,
)

# ---- MSTL with multiple seasonal periods
model = MSTL(season_length=[169, 169 * 5])
sf = StatsForecast(models=[model], freq="5min")
sf = sf.fit(bank_calls.assign(y = lambda df: np.sqrt(df["y"])))
dcmp = sf.fitted_[0, 0].model_

# ---- MSTL with multiple seasonal periods
fig, axes = plt.subplots(5, figsize=(8, 7), sharex=True)
for (ax, column) in zip(axes, dcmp.columns):
    sns.lineplot(data=dcmp, x=dcmp.index, y=column, ax=ax, color="k")
axes[0].set_title(
    "sqrt(Calls) = trend + seasonal169 + seasonal845 + remainder",
    size="medium", loc="left")
axes[-1].set(xlabel="")
fig.suptitle("STL decomposition")
plt.show()

# ---- MSTL with multiple seasonal periods
# Find forecast timestamps: weekdays 7am to 9pm
start = bank_calls["ds"].max() + pd.offsets.Minute(5)
all_5min = pd.date_range(start, start + pd.offsets.Day(7), freq="5min")
fc_ds = all_5min.to_series().loc[lambda x: (
    x.dt.weekday.between(0, 4)
    & x.dt.strftime("%H:%M").between("07:00", "21:00")
)]

# Forecast, back-transform numerical results, and set ds with gaps
fc = sf.predict(h=len(fc_ds), level=[80, 95])
res = fc.select_dtypes(include=np.number)
fc = (
    fc.assign(**res.transform(lambda x: x**2))
    .assign(ds=fc_ds.to_numpy())
    .pipe(fill_gaps, freq="5min")
)

# ---- MSTL with multiple seasonal periods
fig, ax = plt.subplots(figsize=(8, 4))
plot_series(bank_calls_5min, fc, level=[80, 95],
    max_insample_length=169 * (14 + 5),
    xlabel="DateTime [5m]", ylabel="Calls",
    title="Five-minute call volume to bank",
    palette="black_and_blue", rm_legend=False, ax=ax,
    legend_loc="outside lower center")
ax.xaxis.set_major_locator(MaxNLocator(4))
fig

# ---- Dynamic harmonic regression with multiple seasonal periods
features = [
    partial(fourier, season_length=169, k=10),
    partial(fourier, season_length=5 * 169, k=5),
]
bank_calls_fourier, bank_calls_futr_fourier = pipeline(
    bank_calls, features=features, freq="5min", h=len(fc_ds))

# Remove redundant Fourier features
dropcols = ["sin5_845", "cos5_845"]
bank_calls_fourier = bank_calls_fourier.drop(columns=dropcols)
bank_calls_futr_fourier = bank_calls_futr_fourier.drop(columns=dropcols)

model = AutoARIMA(d=0, seasonal=False, nmodels=5)
sf = StatsForecast(models=[model], freq="5min")
sf = sf.fit(bank_calls_fourier)

level = [80, 95]
fc_fourier = (
    sf.predict(h=len(fc_ds), X_df=bank_calls_futr_fourier, level=level)
    .assign(ds=fc_ds.to_numpy())
    .pipe(fill_gaps, freq="5min")
)

# ---- Dynamic harmonic regression with multiple seasonal periods
fig, ax = plt.subplots(figsize=(8, 4))
plot_series(
    bank_calls_5min, fc_fourier, level=level,
    max_insample_length=169 * (14 + 5),
    xlabel="DateTime [5m]", ylabel="Calls",
    title="Five-minute call volume to bank",
    palette="black_and_blue", rm_legend=False, ax=ax,
    legend_loc="outside lower center")
ax.xaxis.set_major_locator(MaxNLocator(4))
fig

# ---- Example: Electricity demand
vic_elec = pd.read_csv("data/vic_elec.csv", parse_dates=["ds"])
fig, axes = plt.subplots(2, 1, sharex=True)
plot_series(vic_elec, ylabel="", ax=axes)

# ---- Example: Electricity demand
vic_elec_df = (
    vic_elec.loc[lambda x: x["ds"] >= "2014"]
    .pivot(index=["ds", "Holiday"], columns="unique_id", values="y")
    .reset_index().rename_axis(None, axis="columns")
    .assign(
        Demand=lambda x: x["Demand"] / 1e3,
        weekend=lambda x: x["ds"].dt.dayofweek.isin([5, 6]),
        Working_Day=lambda x: ~x["Holiday"] & ~x["weekend"],
        Cooling=lambda x: x["Temperature"].clip(lower=18),
        unique_id="VIC",
    )
    .drop(columns=["weekend", "Holiday"])
)

# ---- Example: Electricity demand
fig, ax = plt.subplots()
sns.scatterplot(data=vic_elec_df, x="Temperature", y="Demand",
    hue="Working_Day", palette="tab10", alpha=0.6, ax=ax)
ax.set(
    xlabel="Maximum daily temperature",
    ylabel="Electricity demand (GW)",
)
plt.show()

# ---- Example: Electricity demand
features = [
    partial(fourier, season_length=2 * 24, k=10),
    partial(fourier, season_length=2 * 24 * 7, k=5),
    partial(fourier, season_length=2 * 24 * 365, k=3),
]
vic_elec_fourier, vic_elec_futr_fourier = pipeline(
    vic_elec_df, features=features, freq="30min", h=2 * 48)
model = AutoARIMA(max_d=0, seasonal=False, nmodels=20)
sf = StatsForecast(models=[model], freq="30min")
sf = sf.fit(vic_elec_fourier, target_col="Demand")

# ---- Example: Electricity demand
futr_df = (
    vic_elec_df.assign(ds=lambda x: x["ds"] + pd.to_timedelta("2d"))
    .drop(columns="Demand")
    .merge(vic_elec_futr_fourier)
)
level = [80, 95]
fc = sf.predict(h=len(futr_df), X_df=futr_df, level=level)

# ---- Example: Electricity demand
fig, ax = plt.subplots()
plot_series(
    vic_elec_fourier, fc, level=level, max_insample_length=10 * 48,
    target_col="Demand", xlabel="Time [30m]", ylabel="Demand (MWh)",
    title="Half hourly electricity demand: Victoria",
    palette="black_and_blue", rm_legend=False, ax=ax,
    legend_loc="outside lower center")
ax.xaxis.set_major_locator(MaxNLocator(4))
fig

# ---- Example: Electricity demand
residuals = sf.fitted_[0, 0].model_["residuals"]
fig, axes = plt.subplot_mosaic([["resid", "resid"], ["acf", "hist"]])
axes["resid"].plot(vic_elec_fourier["ds"], residuals, marker=".")
axes["resid"].set(xlabel="Time", ylabel="Innovation Residuals")
plot_acf(residuals, axes["acf"], zero=False, auto_ylims=True,
    bartlett_confint=False)
axes["acf"].xaxis.set_major_locator(MaxNLocator(integer=True))
axes["acf"].set(xlabel="lag [30m]", ylabel="acf", title="")
axes["hist"].hist(residuals, bins=20)
axes["hist"].set(xlabel="residuals", ylabel="count")
plt.show()

# ---- Example: Quarterly cement production
aus_production = pd.read_csv("data/aus_production.csv",
    parse_dates=["ds"])
cement = (
    aus_production.loc[lambda x: x["ds"] >= "1988"]
    [["ds", "Cement"]]
    .rename(columns={"Cement": "y"})
    .assign(unique_id="Cement")
)
train = cement.loc[lambda x: x["ds"] < "2008"]
test = cement.loc[lambda x: x["ds"] >= "2008"]

m = Prophet(yearly_seasonality=2)
m.fit(train)

future = m.make_future_dataframe(periods=10, freq="QS")
fc_prophet = (
    m.predict(future)[["ds", "yhat", "yhat_lower", "yhat_upper"]]
    .rename(columns={
        "yhat": "Prophet",
        "yhat_lower": "Prophet-lo-80",
        "yhat_upper": "Prophet-hi-80",
    })
)

models = [AutoARIMA(season_length=4), AutoETS(season_length=4)]
sf = StatsForecast(models=models, freq="QS")
level = [80]
fc_stats = sf.forecast(df=train, h=10, level=level)
fc = fc_stats.merge(fc_prophet, on="ds")

# ---- Example: Quarterly cement production
plot_series(cement, fc, level=level,
    xlabel="Quarter", ylabel="Cement",
    title="Cement production: Australia",
    palette="black_and_3color", rm_legend=False,
    legend_loc="outside lower center",
)

# ---- Example: Quarterly cement production
evaluation = (
    evaluate(
        fc.merge(test, on=["unique_id", "ds"]),
        metrics=[rmse, mae, mape, partial(mase, seasonality=4)],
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
evaluation

# ---- Example: Half-hourly electricity demand
vic_demand = (
    vic_elec.loc[lambda x: x["unique_id"] == "Demand"]
    .drop(columns="Holiday")
    .rename(columns={"Demand": "y"})
    .assign(unique_id="VIC")
    [["unique_id", "ds", "y"]]
)
train = vic_demand.iloc[:-48]
test = vic_demand.iloc[-48:]

m = Prophet(daily_seasonality=10, weekly_seasonality=5, yearly_seasonality=3)
m.fit(train)
future = m.make_future_dataframe(periods=48 * 2, freq="30min")
fc_prophet = (
    m.predict(future)
    .rename(columns={
        "yhat": "Prophet",
        "yhat_lower": "Prophet-lo-80",
        "yhat_upper": "Prophet-hi-80",
    })
    .assign(resid=lambda x: train["y"] - x["Prophet"])
)
renames = {
    "multiplicative_terms": "multiplicative_term",
    "additive_terms": "additive_term",
}
df = fc_prophet.merge(train[["ds", "y"]]).rename(columns=renames)
columns = ["y", "trend", "multiplicative_term", "additive_term", "resid"]

# ---- Example: Half-hourly electricity demand
fig, axes = plt.subplots(5, sharex=True, figsize=(8, 7))
for (ax, column) in zip(axes, columns):
    sns.lineplot(data=df, x="ds", y=column, ax=ax, color="k")
    ax.set_ylabel(column.replace("_", "\n"))
axes[0].set_title(
  "Demand = trend * (1 + multiplicative_term) + additive_term + resid",
  loc="left")
axes[-1].set(xlabel="", xticks=["2012", "2013", "2014", "2015"])
fig.suptitle("Prophet decomposition")
plt.show()

# ---- Example: Half-hourly electricity demand
resid = fc_prophet[["ds", "resid"]].dropna()
fig, axes = plt.subplot_mosaic([["resid", "resid"], ["acf", "hist"]])
axes["resid"].plot(resid["ds"], resid["resid"], marker=".")
axes["resid"].set(xlabel="Time", ylabel="Innovation Residuals",
    xticks=["2012", "2013", "2014", "2015"])
plot_acf(resid["resid"], axes["acf"], zero=False, auto_ylims=True,
    bartlett_confint=False)
axes["acf"].xaxis.set_major_locator(MaxNLocator(integer=True))
axes["acf"].set(xlabel="lag [30m]", ylabel="acf", title="")
axes["hist"].hist(resid["resid"], bins=20)
axes["hist"].set(xlabel="residuals", ylabel="count")
plt.show()

# ---- Example: Half-hourly electricity demand
sf = StatsForecast(models=[MSTL(season_length=[48, 48 * 7])], freq="30min")
level = [80]
fc_stats = sf.forecast(df=train, h=48, level=level)

prophet_columns = ["ds", "Prophet", "Prophet-lo-80", "Prophet-hi-80"]
fc = fc_stats.merge(fc_prophet[prophet_columns], on="ds")

# ---- Example: Half-hourly electricity demand
plot_series(vic_demand, fc, level=level,
    max_insample_length=48 * 7,
    xlabel="Date", ylabel="Demand (MWh)", title = "Demand (MWh)",
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center",
)

# ---- Example: Half-hourly electricity demand
evaluation = (
    evaluate(
        fc.merge(test, on=["unique_id", "ds"]),
        metrics=[rmse, mae, mape, partial(mase, seasonality=48)],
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
evaluation

# ---- Example: Half-hourly electricity demand
m = AutoARIMAProphet(
    daily_seasonality=10, weekly_seasonality=5, yearly_seasonality=3
)
m.fit(train)

future = m.make_future_dataframe(periods=48 * 2, freq="30min")
fc_ap = m.predict(future)

# ---- Example: A VAR model for forecasting US consumption
us_change = (
    pd.read_csv("data/US_change.csv", parse_dates=["ds"])
    .rename(columns={"y": "Consumption"})
    .drop(columns=["unique_id"])
    .set_index("ds").asfreq("QS")
)
model = VAR(us_change)
fit_aic = model.fit(ic="aic")
fit_bic = model.fit(ic="bic")
print("Lags selected by AIC:", fit_aic.k_ar)
print("Lags selected by BIC:", fit_bic.k_ar)

# ---- Example: A VAR model for forecasting US consumption
fig, axes = plt.subplots(4, figsize=(8, 7), sharex=True)

def plot_one_acf(series, name, ax):
    plot_acf(
        series, ax=ax,
        title=f"ACF of {name} Model Residuals - {series.name}",
        zero=False, auto_ylims=True, bartlett_confint=False)

plot_one_acf(fit_aic.resid["Consumption"], "VAR(5)", ax=axes[0])
plot_one_acf(fit_aic.resid["Income"], "VAR(5)", ax=axes[1])
plot_one_acf(fit_bic.resid["Consumption"], "VAR(1)", ax=axes[2])
plot_one_acf(fit_bic.resid["Income"], "VAR(1)", ax=axes[3])
fig.supylabel("acf")
fig.supxlabel("lag [1Q]")
plt.show()

# ---- Example: A VAR model for forecasting US consumption
lag_order = fit_aic.k_ar
y = us_change.tail(lag_order).to_numpy()
fc80 = fit_aic.forecast_interval(y, steps=8, alpha=0.2)
fc95 = fit_aic.forecast_interval(y, steps=8, alpha=0.05)
fc_var5 = pd.concat([
    pd.DataFrame({
        "unique_id": column,
        "ds": pd.date_range(start="2019-07-01", periods=8, freq="QS"),
        "VAR_5": fc80[0][:, i],
        "VAR_5-lo-80": fc80[1][:, i],
        "VAR_5-hi-80": fc80[2][:, i],
        "VAR_5-lo-95": fc95[1][:, i],
        "VAR_5-hi-95": fc95[2][:, i],
    })
    for (i, column) in enumerate(["Consumption", "Income"])
])

# ---- Example: A VAR model for forecasting US consumption
columns = ["Consumption", "Income"]
plot_us_change = (
    us_change[columns]
    .reset_index()
    .melt(id_vars="ds", var_name="unique_id", value_name="y")
)
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
plot_series(plot_us_change, fc_var5, level=[80, 95],
    max_insample_length=4 * 20, xlabel="", ylabel="",
    palette="black_and_blue", ax=axes, rm_legend=False,
    legend_loc="outside lower center")
fig.supxlabel("Quarter")
fig

# ---- Bootstrapping time series
sf = StatsForecast(models=[MSTL(season_length=4)], freq="QS")
sf = sf.fit(cement)
dcmp = sf.fitted_[0, 0].model_.assign(ds=cement["ds"].to_numpy())

fig, axes = plt.subplots(4, sharex=True)
columns = dcmp.columns[:-1]
for (ax, column) in zip(axes, columns):
    sns.lineplot(data=dcmp, x="ds", y=column, ax=ax, color="black")
axes[0].set_title("Cement = trend + seasonal + remainder", loc="left")
axes[-1].set(xlabel="Quarter")
fig.suptitle("STL decomposition")
plt.show()

# ---- Bootstrapping time series
def blocked_bootstrap(dcmp, block_size, num_sims):
    sim = {}
    num_blocks = np.ceil(len(dcmp) / block_size).astype(int)
    for i in range(num_sims):
        blocks = []
        for _ in range(num_blocks):
            start = np.random.randint(0, len(dcmp) - block_size + 1)
            end = start + block_size
            blocks.append(dcmp["remainder"].iloc[start:end])
        sim[str(i)] = (
            dcmp["trend"]
            + dcmp["seasonal"]
            + pd.concat(blocks, ignore_index=True)[0 : len(dcmp)]
        )
    sim_df = pd.DataFrame(sim)
    return sim_df

sim_df = blocked_bootstrap(dcmp, block_size=8, num_sims=10).assign(
    unique_id=cement.unique_id.iloc[0],
    ds=cement["ds"].to_numpy(),
)
fig, ax = plt.subplots()
plot_series(cement, sim_df,
    xlabel="Quarter [1Q]", ylabel="Tonnes ('000)",
    palette="tab10", ax=ax)
# Re-draw original `cement` time series on top and in black
ax.plot("ds", "y", "k-", data=cement)
fig

# ---- Bagged forecasts
sim_df = blocked_bootstrap(dcmp, 8, 100).assign(
    unique_id="Cement",
    ds=cement["ds"].to_numpy()
)

# ---- Bagged forecasts
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS")
forecasts = []
bootstrap_columns = sim_df.drop(columns=["ds", "unique_id"]).columns
for column in bootstrap_columns:
    train = (
        sim_df[["unique_id", "ds", column]]
        .rename(columns={column: "y"})
    )
    fc = (
        sf.forecast(df=train, h=10)
        .rename(columns={"AutoETS": f"AutoETS_{column}"})
    )
    forecasts.append(fc)

forecasts_df = reduce(lambda left, right: left.merge(right), forecasts)
fig, ax = plt.subplots()
plot_series(cement, forecasts_df,
    xlabel="Quarter [1Q]", ylabel="Tonnes ('000)",
    title="Cement production: bootstrapped forecasts",
    palette="tab20", ax=ax)
ax.plot("ds", "y", "k-", data=cement)
fig

# ---- Bagged forecasts
fc_bootstrap_avg = (
    forecasts_df
    .set_index(["unique_id", "ds"])
    .mean(axis="columns").rename("AvgAutoETS")
    .reset_index()
)
fc_ets = sf.forecast(df=cement, h=10)

fig, ax = plt.subplots()
plot_series(cement, fc_bootstrap_avg.merge(fc_ets),
    xlabel="Quarter [1Q]", ylabel="Tonnes ('000)",
    title="Cement production: bootstrapped forecasts",
    palette="black_and_2color", rm_legend=False, ax=ax,
    legend_loc="outside lower center")
fig
