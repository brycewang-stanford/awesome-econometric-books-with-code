# ---- 7 Time series regression models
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

# ---- 7 Time series regression models
from itertools import combinations
from functools import partial
from typing import Optional

from mlforecast import MLForecast
from mlforecast.target_transforms import GlobalSklearnTransformer
from mlforecast.utils import PredictionIntervals
from scipy import stats
from scipy.stats import pearsonr
from sklearn.metrics import r2_score
from sklearn.preprocessing import FunctionTransformer
from statsmodels.graphics.tsaplots import plot_acf
from statsmodels.stats.diagnostic import acorr_ljungbox
from utilsforecast.feature_engineering import fourier, pipeline, trend

from fpppy.models import LinearRegression

mpl.rcParams['axes.prop_cycle'] = cycler(color=["#569CC6", "#D55F03", "#13A076"])

def plot_diagnostics(
    forecaster,
    model: Optional[str] = None,
    n_lags: int = None,
    target_col: str = "y",
    time_col: str = "ds",
):
    # Plot first model only if no model spec is given
    if model is None:
        model = list(forecaster.models.keys())[0]
    fitted = forecaster.forecast_fitted_values().assign(
        resid=lambda x: x[target_col] - x[model]
    )

    _, axes = plt.subplot_mosaic([["resid", "resid"], ["acf", "hist"]])

    ax = axes["resid"]
    ax.plot(fitted[time_col], fitted["resid"], marker='.')
    ax.set(title="Innovation Residuals")

    ax = axes["acf"]
    plot_acf(
        fitted["resid"], ax=ax, zero=False, lags=n_lags,
        bartlett_confint=False, auto_ylims=True)
    ax.set(title="ACF Plot", xlabel="lag[1]", ylabel='acf')

    ax = axes["hist"]
    ax.hist(fitted["resid"], bins=20)
    ax.set(title="Histogram", xlabel="resid", ylabel="count")

def adj_r2_score(y, y_hat, T, k):
    r2 = r2_score(y, y_hat)
    return 1 - (1 - r2) * (T - 1) / (T - k - 1)

def aic_score(y, y_hat, T, k):
    sse = np.sum((y - y_hat) ** 2)
    return T * np.log(sse / T) + 2 * (k + 2)

def aicc_score(y, y_hat, T, k):
    aic = aic_score(y, y_hat, T, k)
    return aic + (2 * (k + 2) * (k + 3)) / (T - k - 3)

def bic_score(y, y_hat, T, k):
    sse = np.sum((y - y_hat) ** 2)
    return T * np.log(sse / T) + (k + 2) * np.log(T)

def cv_score(mf, model='LinearRegression'):
    fitted_model = mf.models_[model]
    X = fitted_model._X_design
    y = fitted_model._y
    e = fitted_model._residuals
    XtX_inv = np.linalg.pinv(X.T @ X)
    h = np.sum((X @ XtX_inv) * X, axis=1)
    return np.nanmean((e / (1 - h))**2)

# ---- Example: US consumption expenditure
us_change = pd.read_csv("data/US_change.csv", parse_dates=["ds"])
fig, ax = plt.subplots(figsize=(7,3))
ax.plot(us_change["ds"], us_change["Income"], label="Income")
ax.plot(us_change["ds"], us_change["y"], label="Consumption")
ax.set(xlabel="Quarter [1Q]", ylabel="% change")
ax.legend()
plt.show()

# ---- Example: US consumption expenditure
mf = MLForecast(models=LinearRegression(), freq="QS-OCT")
mf.fit(us_change[["ds", "y", "unique_id", "Income"]],
  fitted=True, static_features=[])

# ---- Example: US consumption expenditure
fig, ax = plt.subplots()
ax.scatter(us_change["Income"], us_change["y"], color="k")
ax.plot(us_change["Income"],
  mf.forecast_fitted_values()["LinearRegression"])
ax.set(xlabel="Income (quarterly % change)",
  ylabel="Consumption (quarterly % change)")
plt.show()

# ---- Example: US consumption expenditure
def print_regression_summary_from_model(model):
    X = model._X.values.astype(float)
    y = model._y
    resid = model._residuals
    n, p = X.shape
    X_design = np.hstack([np.ones((n, 1)), X])
    dof = n - p - 1

    # residuals summary
    percentiles = [0, 25, 50, 75, 100]
    labels = ["Min", "1Q", "Median", "3Q", "Max"]
    percentiles_resid = np.percentile(resid, percentiles)
    resid_summary = pd.DataFrame({
        label: [percentile]
        for (label, percentile) in zip(labels, percentiles_resid)
    }, index=[""])

    # coefficients summary
    coef = np.insert(model.coef_, 0, model.intercept_)
    rss = np.sum(resid**2)
    mse = rss / dof
    var_beta = mse * np.linalg.inv(X_design.T @ X_design).diagonal()
    se_beta = np.sqrt(var_beta)
    t_stats = coef / se_beta
    p_values = 2 * (1 - stats.t.cdf(np.abs(t_stats), dof))
    names = ["(Intercept)"] + model._var_names
    stars_lookup = ["***", "**", "*", "."]
    stars_conds = [
        p_values < 0.001, p_values < 0.01,
        p_values < 0.05, p_values < 0.1]
    stars = np.select(stars_conds, stars_lookup, default="")
    coef_summary = pd.DataFrame({
        "Estimate": coef, "Std. Error": se_beta,
        "t value": t_stats, "Pr(>|t|)": p_values, "": stars
    }, index=names)

    # more statistics
    r_squared = model.score(X, y)
    adj_r_squared = 1 - (1 - r_squared) * (n - 1) / dof
    f_stat = (r_squared / p) / ((1 - r_squared) / dof)
    f_pval = 1 - stats.f.cdf(f_stat, p, dof)

    # print the report
    print(f"Residuals:\n{resid_summary}\n\nCoefficients:\n{coef_summary}")
    print(f"---")
    signif_code_str = "0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1"
    print(f"Signif. codes: {signif_code_str}\n")
    print(
        f"Residual standard error: {np.sqrt(mse):.3f}",
        f"on {dof} degrees of freedom",
        f"\nMultiple R-squared: {r_squared:.3f},   ",
        f"Adjusted R-squared: {adj_r_squared:.3f}",
        f"\nF-statistic: {f_stat:.1f} on {p}",
        f"and {dof} DF, p-value: {f_pval:.3g}")

print_regression_summary_from_model(mf.models_["LinearRegression"])

# ---- Example: US consumption expenditure
fig, axes = plt.subplots(nrows=3, ncols=1, sharex=True)
sns.lineplot(data=us_change, x="ds", y="Production", ax=axes[0],
    color="#D55F03", label="Production")
sns.lineplot(data=us_change, x="ds", y="Savings", ax=axes[1],
    color="#569CC6", label="Savings")
sns.lineplot(data=us_change, x="ds", y="Unemployment", ax=axes[2],
    color="#13A076", label="Unemployment")
for ax in axes:
    ax.set(xlabel="", ylabel="")
fig.supxlabel("Quarter")
fig.supylabel("% change")
plt.show()

# ---- Example: US consumption expenditure
columns = ["y", "Income", "Production", "Savings", "Unemployment"]
df = us_change[columns].rename(columns={'y': 'Consumption'})

def corrfunc(x, y, **kws):
    r, pvalue = pearsonr(x, y)
    ax = plt.gca()
    ax.annotate(
        f"Corr: {r:.3f}{'***' if pvalue < 0.05 else ''}",
        xy=(0.5, 0.5), xycoords="axes fraction",
        ha="center", va="center")

g = sns.PairGrid(df)
g.map_diag(sns.histplot)
g.map_upper(corrfunc)
g.map_lower(sns.scatterplot, edgecolor="none")
g.add_legend()
# Move x-axis labels to the top
g.set(xlabel="")
for i, col in enumerate(df.columns):
    g.axes[0, i].set_title(col, size='medium')
plt.show()

# ---- Example: US consumption expenditure
mf = MLForecast(models=LinearRegression(), freq="QS-OCT")
mf.fit(us_change, fitted=True, static_features=[])
print_regression_summary_from_model(mf.models_['LinearRegression'])

# ---- Fitted values
df = mf.forecast_fitted_values().drop(columns="y")
plot_series(us_change, df,
    xlabel="Quarter", ylabel="",
    title="Percent change is US consumption expenditure",
    palette="black_and_orange", rm_legend=False,
    legend_loc="outside lower center")

# ---- Fitted values
fig, ax = plt.subplots()
insample_forecasts = mf.forecast_fitted_values()["LinearRegression"]
ax.scatter(us_change["y"], insample_forecasts, color="k")
ax.axline((0, 0), (1, 1), linestyle="--")
ax.set(
    title="Percent change in US consumption expenditure",
    xlabel="Data (actual values)",
    ylabel="Fitted (predicted values)")
plt.show()

# ---- Example
plot_diagnostics(forecaster=mf, n_lags=22)

# ---- Example
residuals = mf.models_["LinearRegression"]._residuals
acorr_ljungbox(residuals, lags=[10])

# ---- Example
fig, axes = plt.subplots(nrows=2, ncols=2)
columns = ["Income", "Production", "Savings", "Unemployment"]
for ax, column in zip(axes.ravel(), columns):
    ax.scatter(us_change[column], residuals)
    ax.set(title=column)
fig.supylabel("Residuals")
plt.show()

# ---- Example
fig, ax = plt.subplots()
ax.scatter(insample_forecasts, residuals)
ax.set(xlabel="Fitted", ylabel="Residuals")
plt.show()

# ---- Spurious regression
aus_airpassengers = pd.read_csv("data/aus_airpassengers.csv",
    index_col=0, parse_dates=["Year"])
guinea_rice = pd.read_csv("data/guinea_rice.csv",
    index_col=0, parse_dates=["Year"])
aus_airpassengers = (
    aus_airpassengers
    .merge(guinea_rice, on="Year")
    .assign(unique_id="AirPassengers")
)

mf = MLForecast(models=LinearRegression(), freq="YS")
mf.fit(aus_airpassengers, time_col="Year", target_col="Passengers",
    fitted=True, static_features=[])

insample = mf.forecast_fitted_values().assign(
    resid=lambda x: x["Passengers"] - x["LinearRegression"]
)
print_regression_summary_from_model(mf.models_['LinearRegression'])

# ---- Spurious regression
plot_diagnostics(forecaster=mf, target_col="Passengers", time_col="Year",
  n_lags=20)

# ---- Example: Australian quarterly beer production
aus_production = pd.read_csv("data/aus_production_formatted.csv",
    parse_dates=["ds"])
recent_beer = aus_production.loc[lambda x:
    (x["unique_id"] == "Beer") & (x["ds"] >= "1992")
]
plot_series(recent_beer,
    xlabel="Quarter [1Q]", ylabel="Megalitres",
    palette="black", title="Australian quarterly beer production")

# ---- Example: Australian quarterly beer production
fit_beer = recent_beer.copy()
# Add trend
fit_beer, _ = trend(fit_beer, freq="QS")
# Add quarterly indicators
quarter = pd.get_dummies(fit_beer.ds.dt.quarter,
    prefix="Quarter", drop_first=True)
fit_beer = fit_beer.join(quarter)

mf = MLForecast(models=LinearRegression(), freq="QS")
mf.fit(fit_beer, fitted=True, static_features=[])
insample = mf.forecast_fitted_values()
print_regression_summary_from_model(mf.models_['LinearRegression'])
display(fit_beer.head())

# ---- Example: Australian quarterly beer production
plot_series(
    fit_beer, insample.drop(columns="y"),
    xlabel="Quarter", ylabel="Megalitres",
    title="Australian quarterly beer production",
    palette="black_and_orange", rm_legend=False,
    legend_loc="outside lower center")

# ---- Example: Australian quarterly beer production
fig, ax = plt.subplots(figsize=(7, 4.5))
df = insample.assign(Quarter=lambda x: x["ds"].dt.quarter)
sns.scatterplot(data=df, x="y", y="LinearRegression",
    hue="Quarter", palette="r_colors")
ax.axline((0, 0), slope=1, linestyle="--", zorder=-1)
ax.set(
    xlim=(370, 550), ylim=(370, 550),
    xlabel="Actual values", ylabel="Fitted",
    title="Australian quarterly beer production",
)
plt.show()

# ---- Fourier series
fit_beer = recent_beer.copy()
# Add trend
fit_beer, _ = trend(fit_beer, freq="QS")
# Add fourier
fit_beer, _ = fourier(fit_beer, freq="QS", k=2, season_length=4)
# Drop sin2_4 term: sin(pi*t) ~ 0 within floating point rounding
fit_beer = fit_beer.drop(columns="sin2_4")
mf = MLForecast(models=LinearRegression(), freq="QS")
mf.fit(fit_beer, fitted=True, static_features=[])
print_regression_summary_from_model(mf.models_['LinearRegression'])

# ---- 7.5 Selecting predictors
us_change = pd.read_csv("data/US_change.csv", parse_dates=[0])
mf = MLForecast(models=LinearRegression(), freq="QS-OCT")
mf.fit(us_change, fitted=True, static_features=[])
insample = mf.forecast_fitted_values()
insample_forecasts = insample["LinearRegression"]
insample_y = insample["y"]

T = len(insample)
k = len(mf.models_["LinearRegression"].coef_)
adj_r2 = adj_r2_score(insample_y, insample_forecasts, T, k)
cv = cv_score(mf)
aic = aic_score(insample_y, insample_forecasts, T, k)
aicc = aicc_score(insample_y, insample_forecasts, T, k)
bic = bic_score(insample_y, insample_forecasts, T, k)

pd.Series({
    f"Adjusted R^2 score": adj_r2,
    f"CV score": cv,
    f"AIC score": aic,
    f"AICc score": aicc,
    f"BIC score": bic,
})

# ---- Example: Australian quarterly beer production
fit_beer = recent_beer.copy()
features = [trend, partial(fourier, season_length=4, k=1)]
fit_beer_with_predictors, future_predictors = pipeline(
    fit_beer, features=features, freq="QS", h=8)
mf = MLForecast(models=LinearRegression(), freq="QS")
mf.fit(fit_beer_with_predictors, static_features=[],
    prediction_intervals=PredictionIntervals(n_windows=4, h=8))
forecasts = mf.predict(h=8, X_df=future_predictors, level=[80, 95])

plot_series(
  df=fit_beer, forecasts_df=forecasts, level=[80, 95],
  xlabel="Quarter", ylabel="megalitres",
  title="Forecasts of beer production using regression",
  palette="black_and_blue", rm_legend=False,
  legend_loc="outside lower center"
)

# ---- Scenario based forecasting
columns = ["ds", "unique_id", "y", "Income", "Savings", "Unemployment"]
us_change_scenarios = us_change[columns].copy()
mf = MLForecast(models=LinearRegression(), freq="QS-OCT")
mf.fit(us_change_scenarios, static_features=[])
futr_base = mf.make_future_dataframe(h=4)

def rename_regression(df, name):
    new_columns = df.columns.str.replace("LinearRegression", name)
    return df.set_axis(new_columns, axis="columns")

# ---- Scenario based forecasting
# We are using a LinearRegression wrapper that provides
# the add_prediction_intervals() method
model = mf.models_["LinearRegression"]

# Scenario 1 - Increase
futr_df = futr_base.assign(Income=1, Savings=0.5, Unemployment=0)
forecasts_scenario1 = (
    mf.predict(h=4, X_df=futr_df)
    .pipe(model.add_prediction_intervals, futr_df)
    .pipe(rename_regression, "increase")
)

# Scenario 2 - Decrease
futr_df = futr_base.assign(Income=-1, Savings=-0.5, Unemployment=0)
forecasts_scenario2 = (
    mf.predict(h=4, X_df=futr_df)
    .pipe(model.add_prediction_intervals, futr_df)
    .pipe(rename_regression, "decrease")
)

forecasts_df = forecasts_scenario1.merge(forecasts_scenario2)
plot_series(
    us_change_scenarios, forecasts_df,
    level=[80, 95], rm_legend=False,
    xlabel="Quarter [1Q]", ylabel="% change",
    title="US Consumption", palette="black_and_2color",
    legend_loc="outside lower center")

# ---- Example
columns = ["ds", "unique_id", "y", "Income"]
us_change_scenarios = us_change[columns].copy()
mf = MLForecast(models=LinearRegression(), freq="QS-OCT")
mf.fit(us_change_scenarios, static_features=[])
model = mf.models_["LinearRegression"]
futr_base = mf.make_future_dataframe(h=4)

# Scenario 1 - Average increase
futr_df = futr_base.assign(Income=us_change["Income"].mean())
forecasts_scenario1 = (
    mf.predict(h=4, X_df=futr_df)
    .pipe(model.add_prediction_intervals, futr_df)
    .pipe(rename_regression, "average")
)

# Scenario 2 - Extreme increase
futr_df = futr_base.assign(Income=12)
forecasts_scenario2 = (
    mf.predict(h=4, X_df=futr_df)
    .pipe(model.add_prediction_intervals, futr_df)
    .pipe(rename_regression, "extreme")
)

forecasts_df = forecasts_scenario2.merge(forecasts_scenario1)
plt.rcParams["figure.figsize"] = (7, 4.5)
plot_series(
    us_change_scenarios, forecasts_df,
    level=[80, 95], rm_legend=False,
    xlabel="Quarter [1Q]", ylabel="% change",
    title="US Consumption", palette="black_and_2color",
    legend_loc="outside lower center")

# ---- Example: Boston marathon winning times
boston_marathon = pd.read_csv("data/boston_marathon.csv",
    index_col=0, parse_dates=["ds"])
boston_men = (
    boston_marathon.loc[lambda x:
        (x["ds"] >= "1924") & (x["unique_id"] == "Men's open division")
    ]
    .assign(y=lambda x: x["Time"] / 60)
    [["ds", "y", "unique_id"]]
)

# ---- Example: Boston marathon winning times
boston_men, futr_df = trend(boston_men, freq="YS", h=10)

# Fit linear model with trend
mf_linear = MLForecast(models=LinearRegression(), freq="YS")
mf_linear.fit(boston_men, static_features=[], fitted=True,
    prediction_intervals=PredictionIntervals(n_windows=2, h=4))

model_linear = mf_linear.models_["LinearRegression"]
insample = mf_linear.forecast_fitted_values()
insample_forecasts = insample["LinearRegression"]
residuals = insample["y"] - insample_forecasts

fig, axs = plt.subplots(2, figsize=(7,6))
ax = axs[0]
ax.plot(boston_men["ds"], boston_men["y"])
ax.plot(boston_men["ds"], insample_forecasts, color="#D55E00")
ax.set(title="Boston marathon winning times", ylabel="Minutes")
ax = axs[1]
ax.plot(boston_men["ds"], residuals)
ax.set(
    title="Residuals from a linear trend",
    xlabel="Year", ylabel="Minutes",
)
plt.show()

# ---- Example: Boston marathon winning times
# Fit log model with trend
boston_men_log = boston_men.assign(y=np.log(boston_men["y"]))
mf_log = MLForecast(models=LinearRegression(), freq="YS")
mf_log.fit(boston_men_log, static_features=[], fitted=True,
    prediction_intervals=PredictionIntervals(n_windows=2, h=4))

insample = mf_log.forecast_fitted_values()
insample_forecasts_log = np.exp(insample["LinearRegression"])

# Fit model with piecewise linear trend
tr = boston_men.set_index("ds")["trend"]
knots = {
    "knot1": lambda x: (x["trend"] - tr.loc["1950"][0]).clip(lower=0),
    "knot2": lambda x: (x["trend"] - tr.loc["1980"][0]).clip(lower=0),
}
boston_men_pw = boston_men.assign(**knots)
futr_df_pw = futr_df.assign(**knots)
mf_pw = MLForecast(models=LinearRegression(), freq="YS")
mf_pw.fit(boston_men_pw, static_features=[], fitted=True,
    prediction_intervals=PredictionIntervals(n_windows=2, h=4))
insample = mf_pw.forecast_fitted_values()
insample_forecasts_pw = insample["LinearRegression"]

# ---- Example: Boston marathon winning times
level = [95]
forecasts_linear = (
    mf_linear.predict(h=4, X_df=futr_df, level=level)
    .pipe(rename_regression, "linear")
)
forecasts_log = (
    mf_log.predict(h=4, X_df=futr_df, level=level)
    .pipe(rename_regression, "exponential")
)
log_columns = ["exponential", "exponential-lo-95", "exponential-hi-95"]
forecasts_log[log_columns] = np.exp(forecasts_log[log_columns])

forecasts_pw = (
    mf_pw.predict(h=4, X_df=futr_df_pw, level=level)
    .pipe(rename_regression, "piecewise")
)

forecasts_df = forecasts_linear.merge(forecasts_log).merge(forecasts_pw)
fig = plot_series(
    boston_men, forecasts_df, level=level,
    xlabel="Year [1Y]", ylabel="Minutes",
    title="Boston marathon winning times",
    palette="black_and_3color", rm_legend = False,
    legend_loc="outside lower center",
)
ax = fig.axes[0]
ax.plot(insample["ds"], insample_forecasts, color="#D55E00")
ax.plot(insample["ds"], insample_forecasts_log, color="#569CC6")
ax.plot(insample["ds"], insample_forecasts_pw, color="#13A076")
fig
