# ---- Code call-out 7.1: Power curves
import numpy as np
from scipy.stats import norm

Nc1 = 350      
Nc0 = 350      
c1  = 32       
c0  = 33       
SD  = 2.456  
ICC = 0.109    
alpha = 0.05


s1 = (1 + (Nc1 - 1) * ICC) / (c1 * Nc1)
s0 = (1 + (Nc0 - 1) * ICC) / (c0 * Nc0)


SE = np.sqrt(SD**2 * (s0 + s1))

tau = 0.571
power = norm.cdf(tau / SE - norm.ppf(1 - alpha/2))
print("Power:", power)

# ---- Code call-out 7.1: Power curves
target_power = 0.80
threshold = (norm.ppf(target_power) + norm.ppf(1 - alpha/2)) * SE
print("MDE:", threshold)

# ---- Code call-out 7.1: Power curves
import matplotlib.pyplot as plt

effects = np.linspace(0, 1, 51)
power_curve = norm.cdf(effects / SE - norm.ppf(1 - alpha/2))

plt.plot(effects, power_curve)
plt.xlabel(r'True effect ($\tau$)')
plt.ylabel('Power')
plt.ylim(0, 1)
plt.show()

# ---- Code call-out 7.1: Power curves
import pandas as pd

# Standard deviations and ICCs
SDs = np.array([2.456, 2.372, 0.499, 0.500, 0.881, 0.542, 
                0.570, 0.659, 0.524, 0.660, 0.581, 2.613])
ICCs = np.array([0.109, 0.103, 0.016, 0.015, 0.021, 0.035, 
                 0.005, 0.049, 0.015, 0.019, 0.014, 0.033])

# Clustered variance components
n1 = (1 + (350 - 1) * ICCs) / (32 * 350)
n0 = (1 + (350 - 1) * ICCs) / (33 * 350)

# Standard errors
SEs = np.sqrt(SDs**2 * (n0 + n1))

# Range of effects
effect = np.linspace(0, 1, 51)

# Power curves for each SE
power_mat = np.column_stack([norm.cdf(effect / se - norm.ppf(0.975)) for se in SEs])

# Build DataFrame
df = pd.DataFrame(np.column_stack([effect, power_mat]),
                  columns=["effect"] + [f"power_y{i+1}" for i in range(len(SEs))])

# ---- Code call-out 7.1: Power curves
outcome_cols = [c for c in df.columns if c.startswith("power_y")]

# Long format
df_long = df.melt(id_vars="effect",
                  value_vars=outcome_cols,
                  var_name="outcome",
                  value_name="power")

# Keep effects < 0.6
df_long = df_long[df_long["effect"] < 0.6].copy()


labels = [
    "Turkish score", "Math score",
    "Bullying (class)", "Bullying (school)",
    "Sensitivity", "Locus of control",
    "Impulsivity", "Perspective",
    "Wellbeing", "Belonging",
    "Autonomy", "Friendship"
]
mapper = {f"power_y{i+1}": labels[i] for i in range(len(labels))}
df_long["outcome"] = df_long["outcome"].map(mapper)


plt.figure()
for name, grp in df_long.groupby("outcome"):
    grp = grp.sort_values("effect")
    plt.plot(grp["effect"], grp["power"], label=name)

plt.xlabel(r'True effect ($\tau$)')
plt.ylabel('Power')
plt.xticks(np.arange(0.0, 0.61, 0.1))
plt.legend(title=None, fontsize=8, ncol=2)
plt.show()

# ---- Code call-out 7.1: Power curves
# Individual-randomization standard error
SD = 2.456
N_total = 22750
SE_ind = np.sqrt(SD**2 / N_total)

# Effects grid and power
effects = np.linspace(0, 1, 51)
power_no_cluster = norm.cdf(effects / SE_ind - norm.ppf(0.975))

# Plot
plt.figure()
plt.plot(effects, power_no_cluster)
plt.xlabel(r'True effect ($\tau$)')
plt.ylabel('Power')
plt.ylim(0, 1.01)
plt.xticks(np.arange(0.0, 1.01, 0.2))
plt.yticks(np.arange(0.0, 1.01, 0.2))
plt.show()

# ---- Code call-out 7.1: Power curves
# Critical values
z80  = norm.ppf(0.8)
z975 = norm.ppf(0.975)

SD = 2.456

N_04 = 4 * (z80 + z975)**2 / ((0.4**2) / (SD**2))
N_03 = 4 * (z80 + z975)**2 / ((0.3**2) / (SD**2))
N_02 = 4 * (z80 + z975)**2 / ((0.2**2) / (SD**2))
N_01 = 4 * (z80 + z975)**2 / ((0.1**2) / (SD**2))

print("N for effect 0.4:", N_04)
print("N for effect 0.3:", N_03)
print("N for effect 0.2:", N_02)
print("N for effect 0.1:", N_01)

# ---- Code call-out 7.1: Power curves
# Effects grid
effects = np.linspace(0, 1, 51)

# Standard errors for different sample sizes
SE_04 = np.sqrt(2.456**2 / 1184)
SE_03 = np.sqrt(2.456**2 / 2104)
SE_02 = np.sqrt(2.456**2 / 4734)
SE_01 = np.sqrt(2.456**2 / 18938)

z975 = norm.ppf(0.975)

# Power calculations
power_04 = norm.cdf(effects / SE_04 - z975)
power_03 = norm.cdf(effects / SE_03 - z975)
power_02 = norm.cdf(effects / SE_02 - z975)
power_01 = norm.cdf(effects / SE_01 - z975)

# DataFrame
df = pd.DataFrame({
    "effect": effects,
    "N = 592": power_04,
    "N = 1,052": power_03,
    "N = 2,367": power_02,
    "N = 9,469": power_01
})

# Long format
df_long = df.melt(id_vars="effect", var_name="Sample", value_name="Power")
df_long = df_long[df_long["effect"] < 0.6]

# Plot
plt.figure()
for name, grp in df_long.groupby("Sample"):
    plt.plot(grp["effect"], grp["Power"], label=name)
plt.xlabel(r'True effect ($\tau$)')
plt.ylabel('Power')
plt.xticks(np.arange(0, 0.61, 0.1))
plt.legend(title=None)
plt.show()

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
import numpy as np
import pandas as pd

#df, meta = pd.read_stata("data/Charness_Gneezy_2009.dta", convert_missing=True, preserve_dtypes=False), None
#if isinstance(df, tuple): 
#    df, meta = df
df = pd.read_stata("data/Charness_Gneezy_2009.dta")

# Replace 0 with NaN in bmi2
df["bmi2"] = df["bmi2"].replace(0, pd.NA)

if "bmi_diff" in df.columns:
    df = df.drop(columns=["bmi_diff"])

# Keep only rows where one != 1
df = df[df["one"] != 1].copy()

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
vars_ = ["bodyfat", "pulse", "weight", "bmi", "waist", "sbp", "dbp"]

# Create *_diff variables as var1 - var3
for v in vars_:
    df[f"{v}_diff"] = df[f"{v}1"] - df[f"{v}3"]

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
# Initialize DataFrame of p-values with NaN
pvalues = pd.DataFrame(
    data=np.nan,
    index=vars_,
    columns=["uncorrected", "Bonferroni", "Holm", "Romano-Wolf"]
)

print(pvalues)

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
import statsmodels.api as sm
from statsmodels.stats.sandwich_covariance import cov_hc1
from scipy.stats import norm 

for v in vars_:
    y = df[f"{v}_diff"].to_numpy()
    X = sm.add_constant(df["eight"].to_numpy())
    model = sm.OLS(y, X, missing="drop").fit(cov_type='HC1')
    print(model.summary())

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
vars_order = ["bodyfat", "pulse", "waist", "bmi", "weight", "sbp", "dbp"]

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
for v in vars_:
    y = df[f"{v}_diff"].to_numpy()
    X = sm.add_constant(df["eight"].to_numpy())
    model = sm.OLS(y, X, missing="drop").fit()
    
    cov = cov_hc1(model)
    se = np.sqrt(np.diag(cov))
    
    tvals = model.params / se
    pvals = 2 * (1 - norm.cdf(np.abs(tvals)))
    
    # Save p-value for "eight"
    pvalues.loc[v, "uncorrected"] = pvals[1]

print(pvalues)

# ---- Bonferroni’s correction
m = len(vars_order)
pvalues["Bonferroni"] = (pvalues["uncorrected"] * m).clip(upper=1.0)

print(pvalues)

# ---- Holm’s correction
prev = 0.0
n = len(pvalues)

for i, v in enumerate(vars_order):
    m = n - i         
    pval = min(pvalues.loc[v, "uncorrected"] * m, 1.0)

    # enforce monotonicity
    if pval < prev:
        pvalues.loc[v, "Holm"] = prev
    else:
        pvalues.loc[v, "Holm"] = pval
        prev = pval

print(pvalues)

# ---- Romano-Wolf
# Number of bootstrap replications
B = 5000

bstraps = pd.DataFrame(
    data=np.nan,
    index=range(B),
    columns=["bodyfat", "pulse", "waist", "bmi", "weight", "sbp", "dbp"]
)

# ---- Romano-Wolf
beta = {}
tstat = {}

for v in vars_:
    y = df[f"{v}_diff"].to_numpy()
    X = sm.add_constant(df["eight"].to_numpy())
    model = sm.OLS(y, X, missing="drop").fit()
    
    cov = cov_hc1(model)
    se = np.sqrt(np.diag(cov))
    
    coef_eight = model.params[1]   # "eight" is second param
    se_eight   = se[1]
    
    beta[v]  = coef_eight
    tstat[v] = coef_eight / se_eight

print("beta:", beta)
print("tstat:", tstat)

# ---- Romano-Wolf
# Bootstrap loop 
n = len(df)
rng = np.random.default_rng() 

for b in range(B):
    idx = rng.integers(0, n, size=n)
    db = df.iloc[idx].reset_index(drop=True)
    for v in vars_:
        yb = db[f"{v}_diff"].to_numpy()
        Xb = sm.add_constant(db["eight"].to_numpy())
        mb = sm.OLS(yb, Xb, missing="drop").fit()
        covb = cov_hc1(mb)
        se_b = np.sqrt(np.diag(covb))[1]        # SE for "eight"
        t_val = np.abs((mb.params[1] - beta[v]) / se_b)
        bstraps.loc[b, v] = t_val

# ---- Romano-Wolf
plt.hist(bstraps["bodyfat"].dropna(), bins=int((bstraps["bodyfat"].max() - bstraps["bodyfat"].min())/0.1), density=True, edgecolor='black')
plt.xlabel("Bootstrap null |t-statistic|")
plt.ylabel("Density")
plt.show()

# ---- Romano-Wolf
# Step-down null distributions
bstraps = bstraps.assign(
    null_bodyfat = bstraps[["bodyfat","pulse","waist","bmi","weight","sbp","dbp"]].max(axis=1),
    null_pulse   = bstraps[["pulse","waist","bmi","weight","sbp","dbp"]].max(axis=1),
    null_waist   = bstraps[["waist","bmi","weight","sbp","dbp"]].max(axis=1),
    null_bmi     = bstraps[["bmi","weight","sbp","dbp"]].max(axis=1),
    null_weight  = bstraps[["weight","sbp","dbp"]].max(axis=1),
    null_sbp     = bstraps[["sbp","dbp"]].max(axis=1),
    null_dbp     = bstraps["dbp"]
)

# Long format
bstraps_long = bstraps.filter(like="null_").melt(
    var_name="variable", value_name="value"
)

# Relabel variables
labels_map = {
    "null_bodyfat": "Body fat",
    "null_pulse": "Pulse",
    "null_waist": "Waist",
    "null_bmi": "BMI",
    "null_weight": "Weight",
    "null_sbp": "Sistolic BP",
    "null_dbp": "Diastolic BP"
}
bstraps_long["variable"] = bstraps_long["variable"].map(labels_map)

# ---- Romano-Wolf
plt.figure()

for name, grp in bstraps_long.groupby("variable"):
    grp = grp.dropna()
    plt.hist(grp["value"], bins=80, density=True, histtype="step", label=name)

plt.xlabel("Bootstrap |t-statistic| under the null")
plt.ylabel("Density")
plt.legend(loc=(0.85, 0.70), frameon=False)
plt.show()

# ---- Romano-Wolf
prev = 0.0
null_cols = [f"null_{v}" for v in vars_]

for i, v in enumerate(vars_):
    p = np.mean(bstraps[null_cols[i]] > abs(tstat[v]))
    if p < prev:
        p = prev
    pvalues.loc[v, "Romano-Wolf"] = p
    prev = p

print(pvalues)

# ---- Romano-Wolf
import pyfixest as pf

# Fit all 7 models using pyfixest's feols
fits = [pf.feols(f"{v}_diff ~ eight", data=df, vcov="HC1") for v in vars_order]

# Romano-Wolf correction
rw_results = pf.rwolf(fits, param="eight", reps=5000, seed=121316)
print(rw_results)

# Bonferroni for comparison
bonf_results = pf.bonferroni(fits, param="eight")
print(bonf_results)

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm

np.random.seed(121316)

K = 10
n = 100
# numeric 0/1 treatment
treat = (np.random.rand(n) > 0.5).astype(int)

for k in range(1, K + 1):
    # DGP: constant 2, no treatment effect, plus noise
    y = 2 + 0 * treat + np.random.normal(size=n)

    # OLS: y ~ const + treat
    X = sm.add_constant(pd.Series(treat, name="treat"))
    model = sm.OLS(y, X).fit()

    beta = model.params["treat"]
    se = model.bse["treat"]
    z = beta / se

    p_val = norm.cdf(abs(z))
    print(f"p-value of test {k} is: {p_val:g}")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
np.random.seed(1213)

S = 5000
K = 10

rejectK = 0  # total number of rejected tests across all sims
propK = 0    # count of sims with ≥1 rejection
prop2K = 0   # count of sims with ≥2 rejections

crit = norm.ppf(0.975)  # two-sided 5% test (|z| > crit)

for s in range(S):
    # binary 0/1 treatment
    treat = np.random.binomial(1, 0.5, size=100).astype(int)
    rejectAny = 0

    for k in range(K):
        # DGP: constant 2, no treatment effect, plus noise
        y = 2 + 0 * treat + np.random.normal(size=100)

        # OLS: y ~ const + treat
        X = sm.add_constant(pd.Series(treat, name="treat"))
        m = sm.OLS(y, X).fit()

        z = m.params["treat"] / m.bse["treat"]
        if abs(z) > crit:
            rejectK += 1
            rejectAny += 1

    if rejectAny > 0:
        propK += 1
    if rejectAny > 1:
        prop2K += 1

mtr = rejectK / (K * S)  # mean rejection rate across tests
ptr = propK / S          # proportion of sims with ≥1 rejection
p2r = prop2K / S         # proportion of sims with ≥2 rejections

print("Total Tests Rejected: ", rejectK)
print("Mean Tests Rejected:  ", f"{mtr:0.3f}")
print("Proportion ≥1 rejections: ", f"{ptr:0.3f}")
print("Proportion ≥2 rejections: ", f"{p2r:0.3f}")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
np.random.seed(1213)
S = 5000

results = pd.DataFrame({
    "numvars": np.arange(1, 21),
    "propreject": np.nan,
    "prejectAny": np.nan
})

crit = norm.ppf(0.975)  # two-sided 5% test

for K in range(1, 21):
    rejectK = 0
    propAnyK = 0

    for s in range(S):
        treat = np.random.binomial(1, 0.5, size=100).astype(int)
        rejectAny = 0

        for k in range(K):
            y = 2 + np.random.normal(size=100)
            X = sm.add_constant(pd.Series(treat, name="treat"))
            m = sm.OLS(y, X).fit()

            z = m.params["treat"] / m.bse["treat"]
            if abs(z) > crit:
                rejectK += 1
                rejectAny += 1

        if rejectAny > 0:
            propAnyK += 1

    results.loc[results.numvars == K, "propreject"] = rejectK / (K * S)
    results.loc[results.numvars == K, "prejectAny"] = propAnyK / S

print(results)

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
import matplotlib.pyplot as plt

# reshape to long format
df_long = results.melt(
    id_vars="numvars",
    value_vars=["propreject", "prejectAny"],
    var_name="Metric",
    value_name="Proportion"
)

# relabel metrics
metric_labels = {
    "propreject": "Proportion of all hypotheses",
    "prejectAny": "Proportion at least 1 rejection"
}
df_long["Metric"] = df_long["Metric"].map(metric_labels)

# plot
plt.figure(figsize=(8, 5))
for label, group in df_long.groupby("Metric"):
    plt.plot(group["numvars"], group["Proportion"], label=label)

plt.ylabel("Proportion rejected hypotheses")
plt.xlabel("Number of variables in class")
plt.xticks(range(1, 21, 1))
plt.legend(title=None)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

# ---- Indexes and Dimension Reduction
np.random.seed(1213)

n = 1000
r = 0.9

corr = np.full((10, 10), r, dtype=float)
np.fill_diagonal(corr, 1.0)

u = np.random.multivariate_normal(mean=np.zeros(10), cov=corr, size=n)
df = pd.DataFrame(u, columns=[f"u{i}" for i in range(1, 11)])

df["treat"] = (np.random.rand(n) > 0.5).astype(int)

for i in range(1, 10):
    df[f"y{i}"] = df[f"u{i}"]

df["y10"] = 0.5 * df["treat"] + df["u10"]
df["y11"] = 0.5 * df["treat"] + np.random.normal(size=n)

# ---- Indexes and Dimension Reduction
def anderson_index(df, y_vars, control_indicator):
    #Compute Anderson's (2008) inverse-covariance weighted index.
    
    # Subset to control group for computing means, SDs, and covariance
    df_control = df.loc[control_indicator, y_vars]
    
    # Standardise all outcomes using control group mean and SD
    means = df_control.mean()
    sds   = df_control.std(ddof=1)
    
    y_std = (df[y_vars] - means) / sds
    
    # Estimate covariance matrix from control group (of standardised outcomes)
    y_std_control = y_std.loc[control_indicator]
    cov_matrix    = y_std_control.cov()
    
    # Invert the covariance matrix
    cov_inv = np.linalg.inv(cov_matrix.values)
    
    # Weights are the row sums of the inverse covariance matrix
    weights = cov_inv.sum(axis=1)
    
    # Weighted average across outcomes for each observation (np.dot is matrix multiplication)
    index = np.dot(y_std.values, weights) / weights.sum()
    
    return pd.Series(index, index=df.index)

# ---- Indexes and Dimension Reduction
from sklearn.decomposition import PCA

y_vars = [f"y{i}" for i in range(1, 11)]

# Anderson's index (uses function above)
control = df["treat"] == 0
df["AndersonIndex"] = anderson_index(df, y_vars, control)

# Principal-component index (centered, not scaled)
pca = PCA(n_components=1)
df["PCIndex"] = pca.fit_transform(df[y_vars])

# Summary index
df["SumIndex"] = df[y_vars].sum(axis=1)

# Regressions with robust SEs (HC1)
for idx in ["AndersonIndex", "SumIndex", "PCIndex"]:
    X = sm.add_constant(df["treat"])
    y = df[idx]
    res = sm.OLS(y, X).fit().get_robustcov_results(cov_type="HC1")
    print(res.summary().tables[1])

# ---- Indexes and Dimension Reduction
vars2 = [f"y{i}" for i in range(1, 10)] + ["y11"]

df["AndersonIndex2"] = anderson_index(df, vars2, control)

pca2 = PCA(n_components=1)
df["PCIndex2"]  = pca2.fit_transform(df[vars2])
df["SumIndex2"] = df[vars2].sum(axis=1)

for idx in ["AndersonIndex2", "SumIndex2", "PCIndex2"]:
    X = sm.add_constant(df["treat"])
    y = df[idx]
    res = sm.OLS(y, X).fit()
    print(res.summary().tables[1])

# ---- Indexes and Dimension Reduction
np.random.seed(1213)
S = 500
n = 1000
r = 0.9

corr = np.full((10, 10), r, dtype=float)
np.fill_diagonal(corr, 1.0)

cols = [
    "AndersonA_t","AndersonB_t","AndersonC_t","AndersonD_t",
    "PCA_t","PCB_t","PCC_t","PCD_t",
    "SumA_t","SumB_t","SumC_t","SumD_t"
]
results = pd.DataFrame(np.nan, index=range(S), columns=cols)

for s in range(S):
    u = np.random.multivariate_normal(np.zeros(10), corr, size=n)
    df = pd.DataFrame(u, columns=[f"u{i}" for i in range(1, 11)])
    df["treat"] = np.random.binomial(1, 0.5, size=n).astype(int)
    control = df["treat"] == 0

    for i in range(1, 11):
        df[f"y{i}"]  = 1 + df[f"u{i}"]
        df[f"yr{i}"] = 1 + 0.5 * df["treat"] + df[f"u{i}"]
    df["yr11"] = 1 + 0.5 * df["treat"] + np.random.normal(size=n)

    idxC = df["treat"] == 0
    ys = [f"y{i}" for i in range(1, 11)]
    mA = df.loc[idxC, ys].mean(); sA = df.loc[idxC, ys].std(ddof=1)
    df["AndersonIndexA"] = anderson_index(df, ys, control)

    Bvars = [f"y{i}" for i in range(1, 10)] + ["yr10"]
    mB = df.loc[idxC, Bvars].mean(); sB = df.loc[idxC, Bvars].std(ddof=1)
    df["AndersonIndexB"] = anderson_index(df, Bvars, control)

    Cvars = [f"y{i}" for i in range(1, 10)] + ["yr11"]
    mC = df.loc[idxC, Cvars].mean(); sC = df.loc[idxC, Cvars].std(ddof=1)
    df["AndersonIndexC"] = anderson_index(df, Cvars, control)

    Dvars = [f"yr{i}" for i in range(1, 11)]
    mD = df.loc[idxC, Dvars].mean(); sD = df.loc[idxC, Dvars].std(ddof=1)
    df["AndersonIndexD"] = anderson_index(df, Dvars, control)

    df["PCIndexA"] = PCA(n_components=1).fit_transform(df[ys])
    df["PCIndexB"] = PCA(n_components=1).fit_transform(df[Bvars])
    df["PCIndexC"] = PCA(n_components=1).fit_transform(df[Cvars])
    df["PCIndexD"] = PCA(n_components=1).fit_transform(df[Dvars])

    df["SumIndexA"] = df[ys].sum(axis=1)
    df["SumIndexB"] = df[Bvars].sum(axis=1)
    df["SumIndexC"] = df[Cvars].sum(axis=1)
    df["SumIndexD"] = df[Dvars].sum(axis=1)

    tvals = np.zeros(12)
    for i, idx in enumerate(
        ["AndersonIndexA","AndersonIndexB","AndersonIndexC","AndersonIndexD",
         "PCIndexA","PCIndexB","PCIndexC","PCIndexD",
         "SumIndexA","SumIndexB","SumIndexC","SumIndexD"]
    ):
        X = sm.add_constant(df["treat"])
        y = df[idx]
        res = sm.OLS(y, X).fit()
        tvals[i] = res.tvalues["treat"]

    results.iloc[s, :] = tvals

# ---- Indexes and Dimension Reduction
vars_Anderson = ["AndersonA_t","AndersonB_t","AndersonC_t","AndersonD_t"]

xlims = (-3, 11)
xbreaks = np.arange(-3, 12, 1)

for var in vars_Anderson:
    data = results[var].dropna()

    plt.figure(figsize=(6,4))
    # histogram as density
    plt.hist(data, bins=30, density=True, color="grey", edgecolor="black")

    x = np.linspace(-3, 11, 400)
    plt.plot(x, norm.pdf(x, 0, 1), color="red")

    plt.xlim(xlims)
    plt.xticks(xbreaks)
    plt.xlabel("t statistic")
    plt.ylabel("Density")
    plt.grid(False)
    plt.tight_layout()

    plt.show()
    plt.close()

# ---- Indexes and Dimension Reduction
vars_pc = ["PCA_t", "PCB_t", "PCC_t", "PCD_t"]

for var in vars_pc:
    data = results[var].dropna()

    plt.figure(figsize=(6,4))
    plt.hist(data, bins=30, density=True, color="grey", edgecolor="black")

    x = np.linspace(xlims[0], xlims[1], 400)
    plt.plot(x, norm.pdf(x, 0, 1), color="red")

    plt.xlim(xlims)
    plt.xticks(xbreaks)
    plt.xlabel("t statistic")
    plt.ylabel("Density")
    plt.grid(False)
    plt.tight_layout()

    plt.show()
    plt.close()

# ---- Indexes and Dimension Reduction
for var in ["SumA_t", "SumB_t", "SumC_t", "SumD_t"]:
    data = results[var].dropna()

    plt.figure(figsize=(6,4))
    plt.hist(data, bins=30, density=True, color="grey", edgecolor="black")

    x = np.linspace(-3, 11, 400)
    plt.plot(x, norm.pdf(x, 0, 1), color="red")

    plt.xlim(xlims)
    plt.xticks(xbreaks)
    plt.xlabel("t statistic")
    plt.ylabel("Density")
    plt.grid(False)
    plt.tight_layout()

    plt.show()
    plt.close()
