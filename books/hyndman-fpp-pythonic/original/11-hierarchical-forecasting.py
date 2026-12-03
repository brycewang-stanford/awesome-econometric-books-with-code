# ---- 11 Forecasting hierarchical and grouped time series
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

# ---- 11 Forecasting hierarchical and grouped time series
from functools import partial

from IPython.display import Image
from matplotlib.ticker import MaxNLocator
import matplotlib.dates as mdates

from hierarchicalforecast.core import HierarchicalReconciliation
from hierarchicalforecast.evaluation import evaluate
from hierarchicalforecast.methods import (
    BottomUp, TopDown, MiddleOut, MinTrace
)
from hierarchicalforecast.utils import aggregate, HierarchicalPlot
from statsforecast import StatsForecast
from statsforecast.models import AutoETS, Naive
from statsmodels.graphics.tsaplots import plot_acf, plot_pacf
from statsmodels.stats.diagnostic import acorr_ljungbox
from utilsforecast.losses import (
    rmse, mae, mase, scaled_crps, mqloss
)

# ---- Example: Australian tourism hierarchy
state_abbrev = {
    "New South Wales": "NSW",
    "Northern Territory": "NT",
    "Queensland": "QLD",
    "South Australia": "SA",
    "Tasmania": "TAS",
    "Victoria": "VIC",
    "Western Australia": "WA",
}
aus_tourism = (
    pd.read_csv("data/aus_tourism.csv", parse_dates=[1])
    .assign(
        split=lambda x: x["unique_id"].str.split('-'),
        Country="Australia",
        Region=lambda x: x["split"].str[0],
        State=lambda x: x["split"].str[1].replace(state_abbrev),
        Purpose=lambda x: x["split"].str[2],
    )
    .drop(columns="split")
)

# ---- Example: Australian tourism hierarchy
spec = [
    ["Country"],
    ["Country", "State"],
    ["Country", "State", "Region"],
]
Y_df, S_df, tags = aggregate(
    df=aus_tourism.drop(columns=["unique_id"]), spec=spec)
Y_df

# ---- Example: Australian tourism hierarchy
S_df.iloc[:, :5]

# ---- Example: Australian tourism hierarchy
for (tag, unique_ids) in tags.items():
    print(tag)
    print(unique_ids, end='\n\n')

# ---- Example: Australian tourism hierarchy
fig, axes = plt.subplots(3, 3, figsize=(8, 5), sharex=True)
plot_tags = [*tags["Country"], *tags["Country/State"]]
plot_Y_df = Y_df[Y_df["unique_id"].isin(plot_tags)]
plot_series(plot_Y_df, xlabel="", ylabel="", ax=axes)
fig.suptitle("Australian tourism: national and states", fontsize=12)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]")
fig

# ---- Example: Australian tourism hierarchy
states = ["Australia/QLD", "Australia/VIC", "Australia/NT", "Australia/TAS"]
tourism_df = Y_df[Y_df["unique_id"].isin(states)].assign(
  year=lambda x: x["ds"].dt.year, quarter=lambda x: x["ds"].dt.quarter
)
fig, axes = plt.subplots(2, 2, sharex=True)
for ax, state in zip(axes.flat, states):
    state_df = tourism_df.loc[lambda x: x["unique_id"] == state]
    sns.lineplot(data=state_df, x="quarter", y="y",
        hue="year", palette="husl", ax=ax)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set(title=state, xlabel="", ylabel="")
    ax.get_legend().remove()

handles, labels = ax.get_legend_handles_labels()
fig.legend(
    handles, labels, title="Year",
    bbox_to_anchor=(1.02, 0.5), loc="center left",
    borderaxespad=0, frameon=False)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]")
plt.show()

# ---- Example: Australian tourism hierarchy
plot_regions = [
  "North Coast NSW", "Snowy Mountains", "Hunter",
  "New England North West", "Alice Springs", "Darwin",
  "Kakadu Arnhem", "MacDonnell", "Brisbane",
  "Gold Coast", "Northern Outback", "Sunshine Coast",
  "Tropical North Queensland", "Adelaide Hills", "Murraylands",
  "Yorke Peninsula", "Kangaroo Island", "Ballarat",
  "Great Ocean Road", "High Country", "Goulburn", "Australia's Coral Coast",
  "Australia's Golden Outback", "Australia's North West",
  "Australia's North West",
]
aus_tourism_rq = aus_tourism.query("Region in @plot_regions")
plot_states = ["NSW", "NT", "QLD", "SA", "VIC", "WA"]

fig, axs = plt.subplots(2, 3, sharex=True)
for state, ax in zip(plot_states, axs.flatten()):
    plot_state = (
        aus_tourism_rq.query("State == @state")
        .groupby(["Region", "State", "ds"])
        .sum(numeric_only=True)
        .reset_index()
    )
    sns.lineplot(data=plot_state, x="ds", y="y",
        hue="Region", palette="husl", ax=ax, legend=False)
    ax.set(title=state, xlabel="", ylabel="")
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]")
fig.suptitle("Australian tourism: by regions nested within states", x=.53)
plt.show()

# ---- Example: Australian prison population
prison = pd.read_csv("data/prison.csv", index_col=0).assign(
    ds=lambda x: pd.PeriodIndex(x["ds"], freq="Q").to_timestamp(),
    Country="Australia",
)

# ---- Example: Australian prison population
spec = [
    ["Country"],
    ["Country", "State"],
    ["Country", "Gender"],
    ["Country", "Legal"],
    ["Country", "Indigenous"],
    ["Country", "State", "Gender"],
    ["Country", "State", "Legal"],
    ["Country", "Legal", "Gender"],
    ["Country", "State", "Legal", "Gender"],
    ["Country", "State", "Gender", "Legal", "Indigenous"],
]
Y_df, S_df, tags = aggregate(df=prison, spec=spec)

# ---- Example: Australian prison population
Y_df_plot = Y_df.assign(y=Y_df["y"] / 1e3).set_index("unique_id")
key_columns = ["Gender", "Legal", "State"]
mosaic = [3 * ["Country"], key_columns]
fig, axes = plt.subplot_mosaic(mosaic)

# Plot total
df = Y_df_plot.loc["Australia"]
ax = axes["Country"]
sns.lineplot(data=df, x="ds", y="y", ax=axes["Country"])
ax.set(title="Prison population: Total", xlabel="", ylabel="")

# Plot gender, legal, state
all_handles, all_labels = [], []
for key_column in key_columns:
    labels = prison[key_column].unique()
    legend_labels = [f"{key_column}: {label}" for label in labels]
    label_data = pd.concat([
        Y_df_plot.loc[f"Australia/{label}"]
        for label in labels
    ], keys=legend_labels).reset_index(level=0)
    ax = axes[key_column]
    sns.lineplot(data=label_data, x="ds", y="y",
        hue="level_0", palette="husl", ax=ax)
    ax.set(title=key_column, xlabel="", ylabel="")
    ax.get_legend().remove()
    handles, labels = ax.get_legend_handles_labels()
    all_handles.extend(handles), all_labels.extend(labels)

for ax in axes["Country"], axes["Legal"]:
    ax.set(xlabel="Quarter [1Q]")
for ax in axes["Country"], axes["Gender"]:
    ax.set(ylabel="Number of prisoners ('000)")

fig.legend(all_handles, all_labels, title="Series",
    bbox_to_anchor=(1.02, 0.5), loc='center left',
    borderaxespad=0, frameon=False)
plt.show()

# ---- Example: Australian prison population
Y_df_plot = Y_df.assign(y=Y_df["y"] / 1e3).set_index("unique_id")
states = list(tags["Country/State"])
genders = prison["Gender"].unique()
legals = prison["Legal"].unique()

# Set up subplot mosaic
state_gender = [f"{state} Gender" for state in states]
state_legal = [f"{state} Legal" for state in states]
legal_gender = 4 * ["Remanded Gender"] + 4 * ["Sentenced Gender"]
mosaic = [state_gender, state_legal, legal_gender]
# Scale fonts up to suit the figure's width
with plt.rc_context({"font.size": 17, "axes.titlesize": 21,
        "xtick.labelsize": 16, "ytick.labelsize": 16,
        "legend.fontsize": 14, "legend.title_fontsize": 17}):
    fig, axes = plt.subplot_mosaic(mosaic, figsize=(12, 8))

    # Plot state/gender and state/legal
    for key_column in ("Gender", "Legal"):
        for (i, state) in enumerate(states):
            labels = prison[key_column].unique()
            label_data = pd.concat([
                Y_df_plot.loc[f"{state}/{label}"]
                for label in labels
            ], keys=labels).reset_index(level=0)
            ax = axes[f"{state} {key_column}"]
            sns.lineplot(data=label_data, x="ds", y="y",
                hue="level_0", palette="husl", ax=ax)
            ax.set(title=state.removeprefix("Australia/"), xlabel="", ylabel="")
            if i == len(states) - 1:
                ax.legend(title=key_column, bbox_to_anchor=(1.02, 0.5),
                    loc="center left", borderaxespad=0, frameon=False)
            else:
                ax.get_legend().remove()
            ax.xaxis.set_major_locator(mdates.YearLocator(4))
            plt.setp(ax.get_xticklabels(), rotation=90, ha='right')

    # Plot legal/gender
    for (i, legal) in enumerate(legals):
        label_data = pd.concat([
            Y_df_plot.loc[f"Australia/{legal}/{gender}"]
            for gender in genders
        ], keys=genders).reset_index(level=0)
        ax = axes[f"{legal} Gender"]
        sns.lineplot(data=label_data, x="ds", y="y",
            hue="level_0", palette="husl", ax=ax)
        ax.set(title=legal, xlabel="", ylabel="")
        if i == len(legals) - 1:
            ax.legend(title="Gender", bbox_to_anchor=(1.02, 0.5),
                loc="center left", borderaxespad=0, frameon=False)
        else:
            ax.get_legend().remove()

    fig.supylabel("Number of prisoners ('000)")
    fig.supxlabel("Quarter", x=.47)
    plt.show()

# ---- Example: Australian prison population
fig, axes = plt.subplots(1, len(states), figsize=(10, 3.5))
for i, (ax, state) in enumerate(zip(axes, states)):
    df = pd.concat([
        Y_df_plot.loc[f"{state}/{legal}/{gender}"].assign(
            key=f"{legal}/{gender}")
        for legal in legals
        for gender in genders
    ])
    sns.lineplot(data=df, x="ds", y="y",
        hue="key", palette="husl", ax=ax)
    ax.set(title=state.removeprefix("Australia/"), xlabel="", ylabel="")
    ax.get_legend().remove()
    plt.setp(ax.get_xticklabels(), rotation=90, ha='right')

handles, labels = ax.get_legend_handles_labels()
fig.legend(handles, labels, title="Legal/Gender",
    bbox_to_anchor=(1.02, 0.5), loc='center left',
    borderaxespad=0, frameon=False)

fig.suptitle("Australian prison population: bottom-level series", x=.51)
fig.supxlabel("Quarter", x=.51)
fig.supylabel("Number of prisoners ('000)")
plt.show()

# ---- Mixed hierarchical and grouped structure
spec = [
    ["Country", "State"],
    ["Country", "Purpose"],
    ["Country", "State", "Purpose"],
    ["Country", "State", "Region", "Purpose"],
]
Y_df, S_df, tags = aggregate(
    df=aus_tourism.drop(columns=["unique_id"]),
    spec=spec,
)
purposes = list(tags["Country/Purpose"])
plot_Y_df = Y_df[Y_df["unique_id"].isin(purposes)]

fig, axes = plt.subplots(2, 2, sharex=True)
plot_series(plot_Y_df, ax=axes)
for ax in axes.flat:
    ax.set(xlabel="", ylabel="")
fig.suptitle("Australian tourism: by purpose of travel", fontsize=12)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]")
fig

# ---- Mixed hierarchical and grouped structure
Y_df_plot = Y_df.set_index("unique_id")
purposes = aus_tourism["Purpose"].unique()
states = tags["Country/State"]

fig, axes = plt.subplots(2, 4, sharex=True)
for (ax, state) in zip(axes.flat, states):
    label_df = pd.concat([
        Y_df_plot.loc[f"{state}/{purpose}"]
        for purpose in purposes
    ], keys=purposes).reset_index(level=0)
    sns.lineplot(data=label_df, x="ds", y="y",
        hue="level_0", palette="husl", ax=ax)
    ax.set(title=state, xlabel="", ylabel="")
    ax.get_legend().remove()
    plt.setp(ax.get_xticklabels(), rotation=90, ha='right')

handles, labels = ax.get_legend_handles_labels()
fig.legend(handles, labels, title="Purpose",
    bbox_to_anchor=(1.02, 0.5), loc='center left',
    borderaxespad=0, frameon=False)
fig.suptitle("Australian tourism: by purpose of travel and state", x=.53)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter", x=.53)
plt.show()

# ---- Example: Generating bottom-up forecasts
spec = [
    ["Country"],
    ["Country", "State"],
]
Y_df, S_df, tags = aggregate(
    df=aus_tourism.drop(columns=["unique_id"]), spec=spec)

# ---- Example: Generating bottom-up forecasts
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS", n_jobs=-1)
Y_state = Y_df[Y_df["unique_id"].isin(tags["Country/State"])]
Y_hat_df = sf.forecast(h=4, df=Y_state)
Y_hat_country = Y_hat_df.groupby(["ds"])["AutoETS"].sum().reset_index()
Y_hat_country

# ---- Example: Generating bottom-up forecasts
reconcilers = [BottomUp()]
hrec = HierarchicalReconciliation(reconcilers=reconcilers)
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS", n_jobs=-1)
Y_hat_df = sf.forecast(h=4, df=Y_df)
Y_rec_df = hrec.reconcile(Y_hat_df=Y_hat_df,
    Y_df=Y_df, S_df=S_df, tags=tags)
Y_rec_df

# ---- Workflow for forecasting aggregation structures
# Load data
data = ...
# Define aggregation structure and build Y_df object
spec = []
Y_df, S_df, tags = aggregate(df=data, spec=spec)
# Choose a set of models and create the base forecasts
sf = StatsForecast(models=[.....], freq=..., n_jobs=-1)
Y_hat_df = sf.forecast(h=..., df=Y_df)
# Choose a set of reconcilers and reconcile the base forecasts
reconcilers = [BottomUp()]
hrec = HierarchicalReconciliation(reconcilers=reconcilers)
Y_rec_df = hrec.reconcile(Y_hat_df=Y_hat_df,
    Y_df=Y_df, S_df=S_df, tags=tags)

# ---- 11.4 Forecasting Australian domestic tourism
# 2. Define the spec and aggregate the data
spec = [
    ["Country"],
    ["Country", "State"],
    ["Country", "Purpose"],
    ["Country", "State", "Region"],
    ["Country", "State", "Purpose"],
    ["Country", "State", "Region", "Purpose"],
]
Y_df, S_df, tags = aggregate(
    aus_tourism.drop(columns=["unique_id"]), spec)
Y_train_df = Y_df.loc[lambda x: x["ds"] < "2016"]
Y_test_df = Y_df.loc[lambda x: x["ds"] >= "2016"]

# 3. Specify a set of models and forecast
sf = StatsForecast(models=[AutoETS(season_length=4)], freq="QS", n_jobs=-1)
Y_hat_df = sf.forecast(h=8, df=Y_train_df, fitted=True)
Y_fitted_df = sf.forecast_fitted_values()

# 4. Specify the reconcilers
reconcilers = [
    BottomUp(),
    MinTrace(method="ols"),
    MinTrace(method="mint_shrink"),
]

# 5. Reconcile the forecasts
hrec = HierarchicalReconciliation(reconcilers=reconcilers)
Y_rec_df = hrec.reconcile(Y_hat_df=Y_hat_df,
    Y_df=Y_fitted_df, S_df=S_df, tags=tags)

# ---- 11.4 Forecasting Australian domestic tourism
# Helper for simplifying column names
def rename_models(df, labels):
    """Apply at most one string replacement to each column"""
    return df.rename(columns=lambda c: next(
        (c.replace(k, v) for k, v in labels.items() if k in c), c))

renames = {
    "AutoETS/MinTrace_method-mint_shrink": "MinT",
    "AutoETS/MinTrace_method-ols": "OLS",
    "AutoETS/BottomUp": "BottomUp",
    "AutoETS": "Base",
}
Y_rec_df = rename_models(Y_rec_df, renames)

plot_tags = [*tags["Country"], *tags["Country/State"]]
plot_Y_df = Y_df.loc[lambda x: x["unique_id"].isin(plot_tags)
    & (x["ds"] >= "2011")
]
plot_Y_rec_df = Y_rec_df.loc[lambda x: x["unique_id"].isin(plot_tags)]

fig, axes = plt.subplots(3, 3, figsize=(8, 7), sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df, xlabel="", ylabel="",
    palette="black_and_4color", ax=axes)
for ax in axes[-1]:
    plt.setp(ax.get_xticklabels(), rotation=90, ha="right")
handles, labels = axes.flat[-1].get_legend_handles_labels()
fig.legend(handles, labels, bbox_to_anchor=(1.02, 0.5),
    loc='center left', borderaxespad=0, frameon=False)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]", x=.55)
fig

# ---- 11.4 Forecasting Australian domestic tourism
plot_tags = list(tags["Country/Purpose"])
plot_Y_df = Y_df.loc[lambda x: x["unique_id"].isin(plot_tags)
    & (x["ds"] >= "2011")
]
plot_Y_rec_df = (
    Y_rec_df.loc[lambda x: x["unique_id"].isin(plot_tags)]
)

fig, axes = plt.subplots(2, 2, sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df,
    xlabel="", ylabel="", palette="black_and_4color", ax=axes)
handles, labels = axes.flat[-1].get_legend_handles_labels()
fig.legend(handles, labels, bbox_to_anchor=(1.02, 0.5),
    loc='center left', borderaxespad=0, frameon=False)
fig.supylabel("Trips ('000)")
fig.supxlabel("Quarter [1Q]", x=.55)
fig

# ---- 11.4 Forecasting Australian domestic tourism
# Define a set of evaluation tags
eval_tags = {
    "Total": tags["Country"],
    "Purpose": tags["Country/Purpose"],
    "State": tags["Country/State"],
    "Regions": tags["Country/State/Region"],
    "Bottom": tags["Country/State/Region/Purpose"],
}

# Run the evaluation
eval_df = Y_rec_df.merge(Y_test_df, on=["unique_id", "ds"])
evaluation = evaluate(
    df=eval_df, tags=eval_tags, train_df=Y_train_df,
    metrics=[rmse, partial(mase, seasonality=4)],
)

# Format the evaluation table
model_names = "Base", "BottomUp", "MinT", "OLS"
evaluation = (
    evaluation.pivot_table(index="level", columns="metric",
        values=model_names, sort=False)
    .rename(index={"Overall": "All series"})
    .reorder_levels([1, 0], axis="columns")
    .sort_index(axis="columns")
    .rename(columns={"mase": "MASE", "rmse": "RMSE"})
)
evaluation

# ---- 11.6 Forecasting Australian prison population
spec = [
    ["Country"],
    ["Country", "State"],
    ["Country", "Gender"],
    ["Country", "Legal"],
    ["Country", "State", "Gender", "Legal"],
]
prison_scaled = prison.assign(y=prison["y"] / 1e3)
Y_df, S_df, tags = aggregate(prison_scaled, spec)
Y_train_df = Y_df.loc[lambda x: x["ds"] < "2015"]
Y_test_df = Y_df.loc[lambda x: x["ds"] >= "2015"]

models = [AutoETS(season_length=4, model="MAM"), Naive()]
sf = StatsForecast(models=models, freq="QS", n_jobs=-1)
levels = list(range(10, 100, 10))

sf.fit(df=Y_train_df)
Y_hat_df = sf.forecast(h=8, df=Y_train_df, fitted=True, level=levels)
Y_fitted_df = sf.forecast_fitted_values()

reconcilers = [BottomUp(), MinTrace(method="mint_shrink")]
hrec = HierarchicalReconciliation(reconcilers=reconcilers)
Y_rec_df = hrec.reconcile(Y_hat_df=Y_hat_df,
    Y_df=Y_fitted_df, S_df=S_df, tags=tags, level=levels)

renames = {
    'AutoETS/MinTrace_method-mint_shrink': 'AutoETS/MinT',
    'AutoETS/BottomUp': 'AutoETS/BottomUp',
    'AutoETS': 'AutoETS/Base',
    'Naive/MinTrace_method-mint_shrink': 'Naive/MinT',
    'Naive/BottomUp': 'Naive/BottomUp',
    'Naive': 'Naive/Base',
}
model_names = list(renames.values())
Y_rec_df = rename_models(Y_rec_df, renames)

# ---- 11.6 Forecasting Australian prison population
plot_tags = list(tags["Country"])
tag_filt = lambda x: x["unique_id"].isin(plot_tags)
plot_Y_df = Y_df.loc[tag_filt]
plot_Y_rec_df = Y_rec_df.loc[tag_filt]
models = ['AutoETS/Base', 'AutoETS/BottomUp', 'AutoETS/MinT']
fig = plot_series(plot_Y_df, plot_Y_rec_df, level=[90], models=models,
    xlabel="Quarter", ylabel="Number of prisoners ('000)",
    title="Australian prison population (total)",
    palette="black_and_3color", rm_legend=False,
    legend_loc="outside lower center")
fig

# ---- 11.6 Forecasting Australian prison population
plot_tags = list(tags["Country/State"])
tag_filt = lambda x: x["unique_id"].isin(plot_tags)
plot_Y_df = Y_df.loc[tag_filt]
plot_Y_rec_df = Y_rec_df.loc[tag_filt]
models = ['AutoETS/Base', 'AutoETS/MinT']
fig, axes = plt.subplots(4, 2, figsize=(8, 7), sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df,
    level=[90], models=models, xlabel="", ylabel="", ax=axes,
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center")
fig.suptitle("Prison population (by state)", x=.53, fontsize=12)
fig.supylabel("Number of prisoners ('000)")
fig.supxlabel("Quarter", x=.53)
fig

# ---- 11.6 Forecasting Australian prison population
plot_tags = list(tags["Country/Legal"])
tag_filt = lambda x: x["unique_id"].isin(plot_tags)
plot_Y_df = Y_df.loc[tag_filt]
plot_Y_rec_df = Y_rec_df.loc[tag_filt]
models = ['AutoETS/Base', 'AutoETS/MinT']
fig, axes = plt.subplots(1, 2, figsize=(8, 3.5), sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df,
    level=[90], models=models, xlabel="", ylabel="", ax=axes,
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center")
fig.suptitle("Prison population (by legal status)", x=.53, fontsize=12)
fig.supylabel("Number of prisoners ('000)")
fig.supxlabel("Quarter", x=.53)
fig

# ---- 11.6 Forecasting Australian prison population
plot_tags = list(tags["Country/Gender"])
tag_filt = lambda x: x["unique_id"].isin(plot_tags)
plot_Y_df = Y_df.loc[tag_filt]
plot_Y_rec_df = Y_rec_df.loc[tag_filt]
models = ['AutoETS/Base', 'AutoETS/MinT']
fig, axes = plt.subplots(1, 2, figsize=(8, 3.5), sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df,
    level=[90], models=models, xlabel="", ylabel="", ax=axes,
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center")
fig.suptitle("Prison population (by gender)", x=.53, fontsize=12)
fig.supylabel("Number of prisoners ('000)")
fig.supxlabel("Quarter", x=.53)
fig

# ---- 11.6 Forecasting Australian prison population
plot_tags = list(tags["Country/State/Gender/Legal"])
tag_filt = lambda x: x["unique_id"].isin(plot_tags)
states = ["NSW", "QLD", "VIC", "WA"]
state_filt = lambda x: x["unique_id"].str.split("/").str[1].isin(states)
plot_Y_df = Y_df.loc[tag_filt].loc[state_filt]
plot_Y_rec_df = Y_rec_df.loc[tag_filt].loc[state_filt]
models = ['AutoETS/Base', 'AutoETS/MinT']
fig, axes = plt.subplots(4, 4, figsize=(8, 6), sharex=True)
plot_series(plot_Y_df, plot_Y_rec_df,
    level=[90], models=models, xlabel="", ylabel="", ax=axes,
    palette="black_and_2color", rm_legend=False,
    legend_loc="outside lower center")

unique_ids = plot_Y_df["unique_id"].unique()
for (ax, unique_id) in zip(axes.flat, unique_ids):
    _, state, gender, legal = unique_id.split("/")
    ax.set_title(f"{gender} + {legal}\n{state}", size='medium')
    plt.setp(ax.get_xticklabels(), rotation=90, ha='right')
fig.supylabel("Number of prisoners ('000)")
fig.supxlabel("Quarter", x=.53)
fig

# ---- 11.6 Forecasting Australian prison population
# Define a set of evaluation tags
eval_tags = {
    "Total": tags["Country"],
    "State": tags["Country/State"],
    "Legal status": tags["Country/Legal"],
    "Gender": tags["Country/Gender"],
    "Bottom": tags["Country/State/Gender/Legal"],
}
# Run the evaluation and reshape
eval_df = Y_rec_df.merge(Y_test_df, on=["unique_id", "ds"])
evaluation = evaluate(
    df=eval_df, tags=eval_tags, train_df=Y_train_df,
    metrics=[partial(mase, seasonality=4), mqloss],
    level=levels,
)
evaluation = (
    evaluation.pivot_table(index="level", columns="metric",
        values=model_names, sort=False)
    .rename(index={"Overall": "All series"})
    .reorder_levels([1, 0], axis="columns")
    .sort_index(axis="columns")
)
# Calculate CRPS skill score using Naive's CRPS score as the base
crps_ets = evaluation['mqloss'].filter(like="AutoETS").to_numpy()
crps_naive = evaluation['mqloss'].filter(like="Naive").to_numpy()
crps_skill_score = 100 * (crps_naive - crps_ets) / crps_naive
# Keep only AutoETS entries and prettify table
renames_final = {
    f"AutoETS/{name}": name
    for name in ("Base", "BottomUp", "MinT")
}
evaluation_final = (
    evaluation.filter(like="AutoETS")
    .rename(columns={"mqloss": "Skill Score (CRPS)", "mase": "MASE"})
    .reorder_levels([1, 0], axis="columns").sort_index(axis="columns")
    .rename(columns=renames_final)
    .reorder_levels([1, 0], axis="columns").sort_index(axis="columns")
)
evaluation_final.loc[:, "Skill Score (CRPS)"] = crps_skill_score
