# ---- Equivalence between regression and comparison of means
import pandas as pd
import statsmodels.api as sm

data = pd.read_stata("data/Bari_et_al_2024.dta")
data_wave1 = data[data["wave"] == 1]
X = sm.add_constant(data_wave1["A"])
y = data_wave1["biz_ta"]
res = sm.OLS(y, X).fit(cov_type="HC2")
print(res.summary())
coef_treatment = res.params["A"]
print(coef_treatment)

# ---- Equivalence between regression and comparison of means
mean_treatment = data_wave1.loc[data_wave1['A'] == 1, 'biz_ta'].mean()
mean_control = data_wave1.loc[data_wave1['A'] == 0, 'biz_ta'].mean()
diff_means = mean_treatment - mean_control

print(f"Coefficient for treatment in regression: {coef_treatment}")
print(f"Difference in means (Treatment - Control): {diff_means}")
print("The coefficient from the regression should be equal to the difference in means to demonstrate equivalence.")

# ---- Heterogeneity by a baseline covariate \(X\)
import numpy as np

data['temp'] = np.where(data['wave'] == 0, data['mpall'], np.nan)
data['manage'] = data.groupby('id')['temp'].transform(lambda x: x.mean(skipna=True))
data['manage'] = data['manage'] - data['manage'].mean(skipna=True)
data['Amanage'] = data['A'] * data['manage']
print(data['Amanage'].describe())

# ---- Heterogeneity by a baseline covariate \(X\)
import statsmodels.formula.api as smf

model = smf.ols("biz_ta ~ A + manage + Amanage", data=data[data["wave"] == 1]).fit(cov_type="HC2")
print(model.summary())

# ---- Heterogeneity by a baseline covariate \(X\)
import pandas as pd
import matplotlib.pyplot as plt

df_pred = data.loc[data['wave'] == 1].copy()
df_pred['yhat'] = model.predict(df_pred)


fig, ax = plt.subplots()
for grp, grp_df in df_pred.groupby('A'):
    grp_sorted = grp_df.sort_values('manage')
    ls = '-' if grp == 1 else '--'
    col = 'red' if grp == 1 else 'blue'
    lbl = 'Treated' if grp == 1 else 'Untreated'
    ax.plot(grp_sorted['manage'], grp_sorted['yhat'],
            linestyle=ls, color=col, label=lbl, linewidth=1)

ax.set_xlabel('manage')
ax.set_ylabel('Linear prediction')
ax.legend(loc='lower center', ncol=2)
plt.show()

# ---- An Exact p-value
import pandas as pd

data = pd.DataFrame({
    'Y': [34, 27, 29, 14, 18, 24],
    'W': [1, 1, 1, 0, 0, 0]
})

# ---- An Exact p-value
mean_Y1 = data.loc[data['W'] == 1, 'Y'].mean()
mean_Y0 = data.loc[data['W'] == 0, 'Y'].mean()
tau_hat = mean_Y1 - mean_Y0
print("Treatment effect is:", tau_hat)

# ---- An Exact p-value
import numpy as np

permutations = pd.DataFrame({
    'permutation': np.arange(1, 21),
    'effect': np.nan
})
print(permutations)

# ---- An Exact p-value
import itertools

# Generate all 20 permutations and compute effects
effects = []
for combo in itertools.combinations(range(6), 3):
    print(f"Treated units are: {list(combo)}")
    Wperm = [0] * 6
    for idx in combo:
        Wperm[idx] = 1
    df_temp = pd.DataFrame({'Y': data['Y'], 'Wperm': Wperm})
    model = smf.ols("Y ~ Wperm", data=df_temp).fit()
    effects.append(model.params['Wperm'])

permutations = pd.DataFrame({
    'permutation': range(1, len(effects) + 1),
    'effect': effects
})

# ---- An Exact p-value
import matplotlib.pyplot as plt

# Compute effect1 and p-values
effect1 = permutations['effect'].iloc[0]
p1side = (permutations['effect'] >= effect1).mean()
p2side = (permutations['effect'].abs() >= abs(effect1)).mean()

print("One sided p-value:", p1side)
print("Two sided p-value:", p2side)

# Plot histogram
fig, ax = plt.subplots()
ax.hist(permutations['effect'], bins=10, facecolor='lightblue', edgecolor='black')
ax.axvline(x=effect1, color='red', linewidth=1)
ax.set_title("Permutation Distribution of Treatment Effects")
ax.set_xlabel("Effect")
ax.set_ylabel("Count")
plt.show()

# ---- A Real Example
data = pd.read_csv("data/Banerjee_et_al_2021.csv")
model = smf.ols("asset_ind_tot_el1 ~ treatment", data=data).fit()
robust_res = model.get_robustcov_results(cov_type="HC1")
print(robust_res.summary())
assetEffect = model.params["treatment"]
print(assetEffect)

# ---- A Real Example
model_fin = smf.ols("ind_fin_el1 ~ treatment", data=data).fit()
robust_fin = model_fin.get_robustcov_results(cov_type="HC1")
print(robust_fin.summary())
finEffect = model_fin.params["treatment"]
print(finEffect)

# ---- A Real Example
print(data['treatment'].value_counts())

np.random.seed(121316)
data['epsilon'] = np.random.randn(len(data))
data = data.sort_values('epsilon').reset_index(drop=True)
data['Wperm'] = [1]*525 + [0]*(len(data) - 525)


model_perm = smf.ols('asset_ind_tot_el1 ~ Wperm', data=data).fit()
robust_perm = model_perm.get_robustcov_results(cov_type='HC1')
print(robust_perm.summary())

data.drop(columns=['Wperm', 'epsilon'], inplace=True)

# ---- A Real Example
Npermut = 10000
pval = 0

np.random.seed(121316)
n = len(data)

for i in range(Npermut):
    epsilon = np.random.randn(n)
    idx = np.argsort(epsilon)
    Wperm = np.zeros(n, dtype=int)
    # 525 = number of treated units in this dataset
    Wperm[idx[:525]] = 1

    # Generate temporary dataframe of outcome and permuted treatment
    df_temp = pd.DataFrame({'asset_ind_tot_el1': data['asset_ind_tot_el1'], 'Wperm': Wperm})
    model_i = smf.ols("asset_ind_tot_el1 ~ Wperm", data=df_temp).fit()
    
    if abs(model_i.params["Wperm"]) > abs(assetEffect):
        pval += 1

print(pval)
print(pval / Npermut)

# ---- A Real Example
def randomisation_inference(varname, data, Npermut=10000):
    np.random.seed(121316)
    # Observed effect
    model_obs = smf.ols(f"{varname} ~ treatment", data=data).fit()
    obs_effect = model_obs.params['treatment']
    
    # Permutation test
    pval = 0
    n = data.shape[0]
    for _ in range(Npermut):
        epsilon = np.random.randn(n)
        idx = np.argsort(epsilon)
        Wperm = np.zeros(n, dtype=int)
        Wperm[idx[:525]] = 1  # same number of treated as original
        
        # Generate temporary dataframe of outcome and permuted treatment
        df_temp = pd.DataFrame({'asset_ind_tot_el1': data['asset_ind_tot_el1'], 'ind_fin_el1': data['ind_fin_el1'],'Wperm': Wperm})
        model_perm = smf.ols(f"{varname} ~ Wperm", data=df_temp).fit()
        
        if abs(model_perm.params['Wperm']) > abs(obs_effect):
            pval += 1
    
    p_value = pval / Npermut
    print(f"The observed effect of {varname} is {obs_effect} and its p-value is {p_value}")

# ---- A Real Example
randomisation_inference("ind_fin_el1", data)
randomisation_inference("asset_ind_tot_el1", data)

# ---- Code Call-out 2.3: Bootstrap
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf

data = pd.read_stata("data/Chong_et_al_2016.dta")
print(data[['student_id', 'hhid', 'treat']].head(5))

data_clean = data.dropna(subset=['wii_total', 'treat'])
model = smf.ols("wii_total ~ treat", data=data_clean).fit()
print(model.summary())

# ---- Code Call-out 2.3: Bootstrap
model = smf.ols("wii_total ~ treat", data=data_clean).fit()
robust_res = model.get_robustcov_results(cov_type="HC2")
print(robust_res.summary())

# ---- Code Call-out 2.3: Bootstrap
data_bootstrap = data_clean.sample(n=len(data_clean), replace=True, random_state=121316)
print(data_bootstrap[['student_id', 'hhid', 'treat']].head(5))

# ---- Code Call-out 2.3: Bootstrap
model_bootstrap = smf.ols("wii_total ~ treat", data=data_bootstrap).fit()
print(model_bootstrap.summary())

# ---- Code Call-out 2.3: Bootstrap
np.random.seed(121316)
taus = np.empty(1000)
for i in range(1000):
    data_bootstrap = data_clean.sample(n=len(data_clean), replace=True)
    model = smf.ols("wii_total ~ treat", data=data_bootstrap).fit()
    taus[i] = model.params["treat"]

# ---- Code Call-out 2.3: Bootstrap
taus_df = pd.DataFrame({'taus': taus})

# ---- Code Call-out 2.3: Bootstrap
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

p25 = np.quantile(taus_df['taus'], 0.025)
p975 = np.quantile(taus_df['taus'], 0.975)

# Kernel density estimate
data_vals = taus_df['taus'].values
kde = gaussian_kde(data_vals)
x = np.linspace(data_vals.min(), data_vals.max(), 200)
y = kde(x)

# Plot
fig, ax = plt.subplots()
ax.fill_between(x, y, alpha=0.5, color='lightblue')
ax.axvline(p25, linestyle='dashed', color='red')
ax.axvline(p975, linestyle='dashed', color='red')
ax.axvline(57.46253, linestyle='solid', color='grey', linewidth=1)
ax.set_title(r'$\tau$ Empirical Distribution')
ax.set_xlabel(r'$\tau$')
ax.set_ylabel('Density')
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda val, pos: f"{val:.2f}"))

plt.show()

# ---- Code Call-out 2.3: Bootstrap
var_estimate = taus_df['taus'].var()
sd_estimate = taus_df['taus'].std()
ci = taus_df['taus'].quantile([0.025, 0.975])
print(f"The variance estimate is: {var_estimate:.4f} as such, the standard error estimate is: {sd_estimate:.4f}")
print(f"The empirical 95% confidence interval is: [{ci.iloc[0]:.4f}, {ci.iloc[1]:.4f}].")
