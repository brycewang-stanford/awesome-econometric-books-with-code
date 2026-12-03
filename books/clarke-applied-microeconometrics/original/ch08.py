# ---- Estimating QTEs with Experimental Interventions
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.formula.api as smf
from scipy.stats import gaussian_kde
from sklearn.linear_model import LogisticRegression

df = pd.read_stata("data/Dehejia_Wahba_2002.dta")

# Describe data structure
print(df.describe())
print("Treatment counts:")
print(df['treat'].value_counts())

# Group means
print("Mean re78 by treatment:")
print(df.groupby('treat')['re78'].mean())

# Keep Dehejia-Wahba experimental sample
df = df[df['data_id'] == "Dehejia-Wahba Sample"].copy()

# ---- Estimating QTEs with Experimental Interventions
# Kernel density plot
fig, ax = plt.subplots()
sns.kdeplot(df.loc[df['treat'] == 1, 're78'], ax=ax, label='Treated',  color='blue', linewidth=2)
sns.kdeplot(df.loc[df['treat'] == 0, 're78'], ax=ax, label='Control',  color='red',  linewidth=2)
ax.set_xlabel('re78')
ax.legend()
plt.tight_layout()
plt.show()

# ---- Estimating QTEs with Experimental Interventions
q80_treated = df.loc[df['treat'] == 1, 're78'].quantile(0.80)
q80_control = df.loc[df['treat'] == 0, 're78'].quantile(0.80)
print(f"QTE(0.8) = {q80_treated - q80_control:.4f}")

# ---- Estimating QTEs with Experimental Interventions
for q in [0.25, 0.50, 0.75]:
    q1 = df.loc[df['treat'] == 1, 're78'].quantile(q)
    q0 = df.loc[df['treat'] == 0, 're78'].quantile(q)
    print(f"QTE at quantile {q:.2f} = {q1 - q0:.4f}")

mean_treated = df.loc[df['treat']==1, 're78'].mean()
mean_control = df.loc[df['treat']==0, 're78'].mean()

#Compare to ATE
print(f"Mean treated = {mean_treated:.4f}")
print(f"Mean control = {mean_control:.4f}")
print(f"ATE          = {mean_treated - mean_control:.4f}")

# ---- Estimating QTEs with Experimental Interventions
centiles = np.arange(1, 100)
FY1 = np.array([df.loc[df['treat']==1,'re78'].quantile(q/100) for q in centiles])
FY0 = np.array([df.loc[df['treat']==0,'re78'].quantile(q/100) for q in centiles])
diff_cdf = FY1 - FY0

fig, ax = plt.subplots()
ax.plot(FY1, centiles, color='blue',  linewidth=2, label='Treated')
ax.plot(FY0, centiles, color='red',   linewidth=2, linestyle='dashed', label='Control')
ax.set_xlabel('Earnings in 1978')
ax.set_ylabel('Quantile')
ax.legend()
plt.tight_layout()
plt.show()

# ---- Estimating QTEs with Experimental Interventions
fig, ax = plt.subplots()
ax.plot(centiles, diff_cdf, color='black', linewidth=2)
ax.set_xlabel('Quantile')
ax.set_ylabel('QTE')
plt.tight_layout()
plt.show()

# ---- Estimating QTEs with Experimental Interventions
qreg_80 = smf.quantreg('re78 ~ treat', df).fit(q=0.80)
print(qreg_80.summary())

# ---- Estimating QTEs with Experimental Interventions
# Sort and drop one unit (lowest re78 = 0)
df_drop = df.sort_values(['treat','re78']).iloc[1:].copy()

for p in [0.25, 0.50, 0.70]:
    res = smf.quantreg('re78 ~ treat', df_drop).fit(q=p)
    q1  = df_drop.loc[df_drop['treat']==1,'re78'].quantile(p)
    q0  = df_drop.loc[df_drop['treat']==0,'re78'].quantile(p)
    print(f"\n--- Quantile {p:.2f} ---")
    print(f"QR coef on treat: {res.params['treat']:.4f}  se: {res.bse['treat']:.4f}")
    print(f"Direct: treated={q1:.4f}  control={q0:.4f}  effect={q1-q0:.4f}")

# ---- Estimating QTEs and QTTs with non-Experimental Interventions
df = pd.read_stata("data/Dehejia_Wahba_2002.dta")
df = df[(df['data_id'] == "CPS1") | (df['treat'] == 1)].copy()

df['age2']    = df['age']**2
df['age3']    = df['age']**3
df['educ2']   = df['education']**2
df['u74']     = (df['re74'] == 0).astype(int)
df['u75']     = (df['re75'] == 0).astype(int)
df['edure74'] = df['education'] * df['re74']

xvars = ['age','age2','age3','education','educ2','black','hispanic',
         'married','re74','re75','u74','u75','edure74']

# ---- Conditional QTEs
from sklearn.linear_model import QuantileRegressor

X_sk = df[['treat'] + xvars].values
y_sk = df['re78'].values

for tau in [0.25, 0.50, 0.75, 0.80]:
    qr = QuantileRegressor(quantile=tau, alpha=0, solver='highs')
    qr.fit(X_sk, y_sk)
    print(f"tau={tau:.2f}: coef={qr.coef_[0]:.4f}")

# ---- Conditional QTEs
# Bootstrap SE function
def bootstrap_se(X, y, tau, n_boot=20, seed=1213):
    rng  = np.random.default_rng(seed)
    coefs = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        qr  = QuantileRegressor(quantile=tau, alpha=0, solver='highs')
        qr.fit(X[idx], y[idx])
        coefs.append(qr.coef_[0])
    return np.std(coefs)

#Estimate quantile regressions
qte_cond = []
for q in range(20, 96):
    tau = q / 100
    qr  = QuantileRegressor(quantile=tau, alpha=0, solver='highs')
    qr.fit(X_sk, y_sk)
    se  = bootstrap_se(X_sk, y_sk, tau)
    qte_cond.append({
        'quantile': tau,
        'qte':      qr.coef_[0],
        'qte_se':   se
    })

qte_df = pd.DataFrame(qte_cond)

# ---- Conditional QTEs
qte_df['qte_upper'] = qte_df['qte'] + 1.96 * qte_df['qte_se']
qte_df['qte_lower'] = qte_df['qte'] - 1.96 * qte_df['qte_se']

fig, ax = plt.subplots()
ax.plot(qte_df['quantile'], qte_df['qte'],       color='black', linewidth=0.8)
ax.plot(qte_df['quantile'], qte_df['qte_upper'], color='black', linestyle='dashed')
ax.plot(qte_df['quantile'], qte_df['qte_lower'], color='black', linestyle='dashed')
ax.set_xlabel('Quantile')
ax.set_ylabel('Earnings in 1978')
ax.set_xticks(np.arange(0.2, 1.0, 0.1))
ax.set_xticklabels([f'{x:.1f}' for x in np.arange(0.2, 1.0, 0.1)])
plt.tight_layout()
plt.show()

# ---- Unconditional QTEs
import statsmodels.api as sm
from scipy.stats import gaussian_kde as gkde


# Estimate propensity score via logit
X_ps  = df[xvars].values
y_ps  = df['treat'].values
ps_fml_py = sm.Logit(df['treat'], sm.add_constant(df[xvars])).fit(disp=False)
df['pscore'] = ps_fml_py.predict()

def firpo_qte(data, tau, trim=0.001):
    d  = data[(data['pscore'] >= trim) & (data['pscore'] <= 1 - trim)].copy()
    y  = d['re78'].values
    ps = d['pscore'].values
    tr = d['treat'].values
    n  = len(y)

    w  = (tr - ps) / (ps * (1 - ps))
    w  = w - w.mean()
    Pc = np.mean(tr * w)

    ord_idx = np.argsort(y)
    y_s  = y[ord_idx]
    tr_s = tr[ord_idx]
    w_s  = w[ord_idx]

    temp1 = np.cumsum(tr_s * w_s)        / Pc / n
    temp0 = np.cumsum((tr_s - 1) * w_s)  / Pc / n

    ys    = np.unique(y)
    dist1 = np.array([temp1[np.max(np.where(y_s <= yv))] for yv in ys])
    dist0 = np.array([temp0[np.max(np.where(y_s <= yv))] for yv in ys])

    q1 = ys[max(0, np.sum(dist1 <= tau) - 1)]
    q0 = ys[max(0, np.sum(dist0 <= tau) - 1)]
    return q1 - q0

print("Unconditional QTEs (trim=0.001):")
for tau in [0.25, 0.50, 0.75, 0.80]:
    print(f"  tau={tau:.2f}: coef={firpo_qte(df, tau, trim=0.001):.4f}")

print("\nUnconditional QTEs (trim=0):")
for tau in [0.25, 0.50, 0.75, 0.80]:
    print(f"  tau={tau:.2f}: coef={firpo_qte(df, tau, trim=0):.4f}")

print("\nUnconditional QTEs (trim=0.05):")
for tau in [0.25, 0.50, 0.75, 0.80]:
    print(f"  tau={tau:.2f}: coef={firpo_qte(df, tau, trim=0.05):.4f}")

# ---- Confirming Discontinuities in Treatment Eligility
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from statsmodels.regression.linear_model import OLS
import statsmodels.api as sm

data = pd.read_stata("data/LondonoVelez_et_al_2020.dta")
data = data[(data['icfes_per'] == 20142) & (data['eligible_saber11'] == 1)].copy()

# ---- Confirming Discontinuities in Treatment Eligility
data_plot = data[np.abs(data['running_sisben']) < 50].copy()
data_plot['cut_int'] = (np.floor(data_plot['running_sisben'] / 2) * 2).astype(int)

bin_means = (data_plot.groupby('cut_int')['beneficiary_spp']
             .mean().reset_index()
             .rename(columns={'beneficiary_spp':'bin'}))
bin_means['midpoint'] = bin_means['cut_int'] + 1

fig, ax = plt.subplots(figsize=(9, 5))

for mask_col in [data_plot['running_sisben'] < 0,
                 data_plot['running_sisben'] >= 0]:
    d  = data_plot[mask_col]
    X  = sm.add_constant(d['running_sisben'].values)
    m  = OLS(d['beneficiary_spp'].values, X).fit()

    xs      = np.linspace(d['running_sisben'].min(), d['running_sisben'].max(), 200)
    X_pred  = sm.add_constant(xs)
    # Grab 95% CIs for plot
    pred    = m.get_prediction(X_pred)
    summary = pred.summary_frame(alpha=0.05)

    # Plot 95% CIs iteratively (fill in scatter below)
    ax.plot(xs, summary['mean'], color='red', linewidth=2)
    ax.fill_between(xs, summary['mean_ci_lower'], summary['mean_ci_upper'],
                    color='grey', alpha=0.3)

ax.scatter(bin_means['midpoint'], bin_means['bin'],
           color='black', s=40, marker='o', facecolors='none')
ax.set_xlabel('Distance to eligibility threshold')
ax.set_ylabel('Proportion beneficiaries')
ax.axvline(x=0, color='black', linestyle='dotted', linewidth=1)
plt.tight_layout()
plt.show()

# ---- Visualising Multiple Treatment Cut-offs
def plot_cutoff(df, area, cutoff, title):
    d = df[df['sisben_area'] == area].copy()
    d['cut_int'] = (np.floor(d['sisben_score'] / 2) * 2).astype(int)
    bins = (d.groupby('cut_int')['beneficiary_spp'].mean()
             .reset_index().rename(columns={'beneficiary_spp':'bin'}))
    bins['midpoint'] = bins['cut_int'] + 1

    fig, ax = plt.subplots(figsize=(6, 4))

    for mask in [d['sisben_score'] < cutoff, d['sisben_score'] >= cutoff]:
        sub = d[mask]
        if len(sub) < 2:
            continue
        X      = sm.add_constant(sub['sisben_score'].values)
        m      = OLS(sub['beneficiary_spp'].values, X).fit()
        xs     = np.linspace(sub['sisben_score'].min(), sub['sisben_score'].max(), 200)
        X_pred = sm.add_constant(xs)
        pred   = m.get_prediction(X_pred).summary_frame(alpha=0.05)
        ax.plot(xs, pred['mean'], color='red', linewidth=2)
        ax.fill_between(xs, pred['mean_ci_lower'], pred['mean_ci_upper'],
                        color='grey', alpha=0.3)

    ax.scatter(bins['midpoint'], bins['bin'], color='black', s=15,
               marker='o', facecolors='none')
    ax.axvline(cutoff, color='red', linewidth=1, linestyle='dashed')
    ax.set_title(title)
    ax.set_xlabel('sisben_score')
    ax.set_ylabel('SPP Beneficiary')
    plt.tight_layout()
    plt.show()

plot_cutoff(data, area='Rural area',      cutoff=40.75, title='Rural')
plot_cutoff(data, area='Main metro area', cutoff=57.21, title='Metropolitan')

# ---- Visualising Multiple Treatment Cut-offs
from statsmodels.nonparametric.kernel_regression import KernelReg

# Bin means: one row per bin per area
data['bin_score'] = np.floor(data['sisben_score'] / 2) * 2 + 1  # midpoint

bins = (data.groupby(['sisben_area', 'bin_score'])['spadies_any']
        .mean().reset_index()
        .rename(columns={'spadies_any': 'bin_mean'}))

bins_hi = bins[bins['sisben_area'] == 'Main metro area']
bins_lo = bins[bins['sisben_area'] == 'Rural area']

# Local polynomial fits
def lp_fit(df_sub, bw=10, n_grid=200):
    ok = df_sub[['sisben_score','spadies_any']].dropna()
    if len(ok) < 5:
        return pd.DataFrame({'x':[],'y':[]})
    xs = np.linspace(ok['sisben_score'].min(), ok['sisben_score'].max(), n_grid)
    kr = KernelReg(endog=ok['spadies_any'].values, exog=ok['sisben_score'].values,
                   var_type='c', reg_type='ll', bw=[bw])
    ys, _ = kr.fit(xs)
    return pd.DataFrame({'x': xs, 'y': ys})

fit_ll = lp_fit(data[(data['sisben_area']=='Rural area')      & (data['running_sisben']< 0)])
fit_lr = lp_fit(data[(data['sisben_area']=='Rural area')      & (data['running_sisben']>=0)])
fit_hl = lp_fit(data[(data['sisben_area']=='Main metro area') & (data['running_sisben']< 0)])
fit_hr = lp_fit(data[(data['sisben_area']=='Main metro area') & (data['running_sisben']>=0)])

fig, ax = plt.subplots(figsize=(9, 5))

ax.scatter(bins_hi['bin_score'], bins_hi['bin_mean'],
           marker='o', facecolors='none', edgecolors='navy', s=40, label='High cut-off')
ax.scatter(bins_lo['bin_score'], bins_lo['bin_mean'],
           marker='s', facecolors='none', edgecolors='red',  s=40, label='Low cut-off')

for fit, col, ls in [(fit_ll,'red','dashed'),  (fit_lr,'red','dashed'),
                     (fit_hl,'navy','dashdot'), (fit_hr,'navy','dashdot')]:
    if len(fit):
        ax.plot(fit['x'], fit['y'], color=col, linestyle=ls, linewidth=0.9)

ax.set_xlabel('SISBEN wealth index')
ax.set_ylabel('Studying any tertiary education')
ax.legend(loc='lower right')
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:.1f}'))
plt.tight_layout()
plt.show()

# ---- Extrapolating Treatment Effects Away from the Cut-off
# Reload full data to ensure lprobust has the complete unfiltered sample
data = pd.read_stata("data/LondonoVelez_et_al_2020.dta")
data = data[(data['icfes_per'] == 20142) & (data['eligible_saber11'] == 1)].copy()

import rpy2.robjects as ro
ro.r('library(nprobust)')

def lprobust_py(y, x, eval_pts, covgrid=False, bwselect='mse-dpi'):
    ro.globalenv['lp_y']    = ro.FloatVector(y.astype(float).tolist())
    ro.globalenv['lp_x']    = ro.FloatVector(x.astype(float).tolist())
    ro.globalenv['lp_eval'] = ro.FloatVector([float(e) for e in eval_pts])
    if covgrid:
        ro.globalenv['lp_bwselect'] = ro.StrVector([bwselect])
        res = ro.r('lprobust(y=lp_y, x=lp_x, eval=lp_eval, covgrid=TRUE, bwselect=lp_bwselect)')
    else:
        res = ro.r('lprobust(y=lp_y, x=lp_x, eval=lp_eval)')
    est    = np.array(res.rx2('Estimate'))
    cov_rb = np.array(res.rx2('cov.rb')) if covgrid else None
    return est, cov_rb

mask_ll = (data['sisben_area'] == 'Rural area')      & (data['sisben_score'] <  40.75)
mask_lr = (data['sisben_area'] == 'Rural area')      & (data['sisben_score'] >= 40.75)
mask_h  = (data['sisben_area'] == 'Main metro area') & (data['sisben_score'] <  57.21)

est0, _ = lprobust_py(data.loc[mask_ll,'spadies_any'].values,
                      data.loc[mask_ll,'sisben_score'].values, [40.75])
mu_0_l_l = est0[0,4];  v_0_l_l = est0[0,7]**2

est1, _ = lprobust_py(data.loc[mask_lr,'spadies_any'].values,
                      data.loc[mask_lr,'sisben_score'].values, [50.0])
mu_1_l_x = est1[0,4];  v_1_l_x = est1[0,7]**2

est2, cov_rb = lprobust_py(data.loc[mask_h,'spadies_any'].values,
                           data.loc[mask_h,'sisben_score'].values,
                           [40.75, 50.0], covgrid=True)
mu_0_h_l = est2[0,4];  v_0_h_l = est2[0,7]**2
mu_0_h_x = est2[1,4];  v_0_h_x = est2[1,7]**2
cov_rho  = cov_rb[1,0]

effect   = mu_1_l_x - (mu_0_h_x + mu_0_l_l - mu_0_h_l)
variance = v_0_l_l + v_1_l_x + v_0_h_l + v_0_h_x - 2 * cov_rho
print(f"Effect at 50 is: {effect:.6f}")
print(f"Variance at 50 is: {variance:.6f}")

# ---- Extrapolating Treatment Effects Away from the Cut-off
grid_vals = np.arange(41, 57.2, 0.8)
results   = []

for num in grid_vals:
    # mu_0_l_l (always at 40.75)
    est0, _  = lprobust_py(data.loc[mask_ll,'spadies_any'].values,
                           data.loc[mask_ll,'sisben_score'].values, [40.75])
    b0, v0   = est0[0,4], est0[0,7]**2

    # mu_1_l_x at num
    est1, _  = lprobust_py(data.loc[mask_lr,'spadies_any'].values,
                           data.loc[mask_lr,'sisben_score'].values, [num])
    b1, v1   = est1[0,4], est1[0,7]**2

    # mu_0_h at 40.75 and num
    est2, cov_rb = lprobust_py(data.loc[mask_h,'spadies_any'].values,
                               data.loc[mask_h,'sisben_score'].values,
                               [40.75, num], covgrid=True)
    b2, v2   = est2[0,4], est2[0,7]**2
    b3, v3   = est2[1,4], est2[1,7]**2
    cov      = cov_rb[1,0]

    effect   = b1 - (b3 + b0 - b2)
    variance = v0 + v1 + v2 + v3 - 2 * cov
    results.append({'runvar': num, 'estimate': effect, 'std_error': np.sqrt(variance)})

res_df = pd.DataFrame(results)
res_df['LB'] = res_df['estimate'] + 1.96 * (-res_df['std_error'])
res_df['UB'] = res_df['estimate'] + 1.96 *   res_df['std_error']

fig, ax = plt.subplots(figsize=(8, 5))
ax.fill_between(res_df['runvar'], res_df['LB'], res_df['UB'],
                alpha=0.3, color='grey')
ax.scatter(res_df['runvar'], res_df['estimate'], color='black', s=20)
ax.axhline(0, linestyle='dashed', color='black')
ax.set_xlabel('Running variable')
ax.set_ylabel('Extrapolated ATT')
plt.tight_layout()
plt.show()

# ---- Code Call-out 8.3: Marginal Treatment Effects
import pandas as pd
import numpy as np
import os
import statsmodels.api as sm


data = pd.read_stata("data/Carneiro_et_al_2017.dta")

X = [
    "age", "age2",
    "r_protest", "r_cathol", "r_other",
    "elem_f", "jsec_f", "edumiss_f",
    "elem_m", "jsec_m", "edumiss_m",
    "rural", "kmsd",
    "prov_NSUM", "prov_WSUM", "prov_SSUM", "prov_LAMP",
    "prov_JAKA", "prov_CJAV", "prov_YOGI", "prov_EJAV",
    "prov_BALI", "prov_WNUSA", "prov_SKALI", "prov_SSUL"
]

INT_vars = [v for v in data.columns if v.startswith("INT_")]

vars_all = ["learnhr00", "dschool", "kmsmp"] + X + INT_vars

data["touse"] = data[vars_all].notna().all(axis=1).astype(int)

data_sample = data.loc[data["touse"] == 1].copy()
data_sample['learnhr00'].describe()

# ---- Propensity Score Estimation and Common Support
model_vars = ["kmsmp"] + INT_vars + X

y = data_sample["dschool"]
Xmat = data_sample[model_vars]
Xmat = sm.add_constant(Xmat)

logit_ps = sm.Logit(y, Xmat).fit(disp=False)

data_sample["ps_manual"] = logit_ps.predict(Xmat)

# ---- Propensity Score Estimation and Common Support
import matplotlib.pyplot as plt
import seaborn as sns

psvar = "ps_manual"

# --- Subsets ---
df0 = data_sample.loc[(data_sample["dschool"] == 0) & (data_sample[psvar].notna())]
df1 = data_sample.loc[(data_sample["dschool"] == 1) & (data_sample[psvar].notna())]

# --- Panel setup ---
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)

# --- Panel 1: dschool == 0 ---
sns.histplot(
    data=df0,
    x=psvar,
    bins=30,
    stat="probability",      
    color="grey",
    edgecolor="black",
    ax=axes[0]
)
axes[0].set_ylim(0, 0.10)
axes[0].set_xlim(0, 1)
axes[0].set_xticks(np.arange(0, 1.1, 0.2))
axes[0].set_xlabel("less than upper secondary")
axes[0].set_ylabel("")

# --- Panel 2: dschool == 1 ---
sns.histplot(
    data=df1,
    x=psvar,
    bins=30,
    stat="probability",     
    color="grey",
    edgecolor="black",
    ax=axes[1]
)
axes[1].set_ylim(0, 0.10)
axes[1].set_xlim(0, 1)
axes[1].set_xticks(np.arange(0, 1.1, 0.2))
axes[1].set_xlabel("upper secondary")
axes[1].set_ylabel("")
plt.tight_layout()
plt.show()

# ---- Propensity Score Estimation and Common Support
import patsy

formula_outcome = "learnhr00 ~ " + " + ".join(X)

fit1 = sm.OLS.from_formula(formula_outcome, data=data_sample[data_sample["dschool"] == 1]).fit()
delta1_hat = fit1.params

fit0 = sm.OLS.from_formula(formula_outcome, data=data_sample[data_sample["dschool"] == 0]).fit()
delta0_hat = fit0.params

delta_diff = delta1_hat - delta0_hat

y, X_mat = patsy.dmatrices(formula_outcome, data_sample, return_type="dataframe")

data_sample["index_X"] = X_mat.dot(delta_diff)

# ---- Propensity Score Estimation and Common Support
from scipy.stats import gaussian_kde

x_idx = data_sample["index_X"].to_numpy()
p_ps  = data_sample["ps_manual"].to_numpy()

values = np.vstack([x_idx, p_ps])          
kde = gaussian_kde(values)

n_grid = 50
x_grid = np.linspace(x_idx.min(), x_idx.max(), n_grid)
p_grid = np.linspace(0.0, 1.0, n_grid)

Xg, Pg = np.meshgrid(x_grid, p_grid)      
positions = np.vstack([Xg.ravel(), Pg.ravel()])

Z = kde(positions).reshape(Xg.shape)       
z_joint = Z.T                             

row_sums = z_joint.sum(axis=1, keepdims=True)
row_sums[row_sums == 0] = np.nan          

z_cond = z_joint / row_sums

# ---- Propensity Score Estimation and Common Support
import plotly.graph_objects as go

fig = go.Figure(
    data=[
        go.Surface(
            x=x_grid,        
            y=p_grid,        
            z=z_cond.T      
        )
    ]
)

fig.update_layout(
    title="Support of P conditional on X index",
    scene=dict(
        xaxis_title="X(δ1 - δ0) index",
        yaxis_title="P (propensity score)",
        zaxis_title="f(P | X)"
    )
)

# ---- Propensity Score Estimation and Common Support
# Common support
CS_min = max(
    data_sample.loc[data_sample['dschool']==1, 'ps_manual'].min(),
    data_sample.loc[data_sample['dschool']==0, 'ps_manual'].min()
)
CS_max = min(
    data_sample.loc[data_sample['dschool']==1, 'ps_manual'].max(),
    data_sample.loc[data_sample['dschool']==0, 'ps_manual'].max()
)

data_sample['CS_dummy'] = (
    (data_sample['ps_manual'] >= CS_min) &
    (data_sample['ps_manual'] <= CS_max)
).astype(int)

print(data_sample['CS_dummy'].value_counts())
print(data_sample['CS_dummy'].value_counts(normalize=True).round(4))

data_sample = data_sample[data_sample['CS_dummy'] == 1].copy()

# ---- A Parametric Approach
# Interactions of covariates with propensity score
for v in X:
    data_sample[f'PX_{v}'] = data_sample['ps_manual'] * data_sample[v]
PX_vars = [f'PX_{v}' for v in X]

# Quartic polynomial plus covariate interactions
all_vars = (X + PX_vars +
            ['ps_manual'] +
            [f'ps_manual_{i}' for i in range(2, 5)])

data_sample['ps_manual_2'] = data_sample['ps_manual']**2
data_sample['ps_manual_3'] = data_sample['ps_manual']**3
data_sample['ps_manual_4'] = data_sample['ps_manual']**4

rhs_vars = (X + PX_vars +
            ['ps_manual','ps_manual_2','ps_manual_3','ps_manual_4'])

Xmat  = sm.add_constant(data_sample[rhs_vars].astype(float))
Y_ps  = sm.OLS(data_sample['learnhr00'].astype(float), Xmat).fit(cov_type='HC1')
print(Y_ps.summary())

# ---- A Parametric Approach
# Analytic derivative: dE[Y|P,X]/dP evaluated on a grid
# averaged over observed X values
b = Y_ps.params

# PX terms that are not NaN (some may be dropped due to collinearity)
PX_in_model = [v for v in PX_vars if v in b.index and not np.isnan(b[v])]
X_in_model  = [v.replace('PX_','') for v in PX_in_model]

# Average PX contribution over observed X (constant across ps grid)
X_mat      = data_sample[X_in_model].astype(float).values
px_contrib = np.mean(X_mat @ np.array([b[v] for v in PX_in_model]))

ps_grid  = np.linspace(0, 1, 101)
mte_vals = (b['ps_manual']
            + 2 * b['ps_manual_2'] * ps_grid
            + 3 * b['ps_manual_3'] * ps_grid**2
            + 4 * b['ps_manual_4'] * ps_grid**3
            + px_contrib)

# Delta-method SE for polynomial terms only
dmte = np.column_stack([
    np.ones_like(ps_grid),
    2 * ps_grid,
    3 * ps_grid**2,
    4 * ps_grid**3
])
poly_idx = ['ps_manual','ps_manual_2','ps_manual_3','ps_manual_4']
cov_sub  = Y_ps.cov_params().loc[poly_idx, poly_idx].values
se_mte   = np.sqrt(np.diag(dmte @ cov_sub @ dmte.T))

lo = mte_vals - 1.645 * se_mte
hi = mte_vals + 1.645 * se_mte

fig, ax = plt.subplots(figsize=(8, 5))
ax.fill_between(ps_grid, lo, hi, alpha=0.3, color='grey')
ax.plot(ps_grid, mte_vals, color='black', linewidth=2)
ax.set_xlabel('Propensity score, P(Z, X)')
ax.set_ylabel('MTE')
plt.tight_layout()
plt.show()

# ---- Policy Relevant Treatment Effects
# Build MTE grid from parametric estimates (same as above)
ps_grid_vals = np.arange(0, 1.01, 0.01)
mte_grid_vals = (b['ps_manual']
                 + 2 * b['ps_manual_2'] * ps_grid_vals
                 + 3 * b['ps_manual_3'] * ps_grid_vals**2
                 + 4 * b['ps_manual_4'] * ps_grid_vals**3
                 + px_contrib)

mte_grid_df = pd.DataFrame({
    '_at': np.arange(1, len(ps_grid_vals) + 1),
    'ps_grid': ps_grid_vals,
    '_margin': mte_grid_vals
})

# Merge MTE onto individual propensity scores
data_sample['_at'] = (data_sample['ps_manual'] * 100).round().astype(int) + 1
data_mte = data_sample.merge(mte_grid_df[['_at', '_margin']], on='_at', how='left')

# ---- Policy Relevant Treatment Effects
# Low resistance untreated individuals
low_res = data_mte.loc[
    (data_mte['ps_manual'] >= 0.05) &
    (data_mte['ps_manual'] <  0.20) &
    (data_mte['dschool']   == 0)
]
print("Low resistance MTE:")
print(low_res['_margin'].describe())

# High resistance untreated individuals
high_res = data_mte.loc[
    (data_mte['ps_manual'] >= 0.55) &
    (data_mte['ps_manual'] <  0.70) &
    (data_mte['dschool']   == 0)
]
print("High resistance MTE:")
print(high_res['_margin'].describe())

# ---- Policy Relevant Treatment Effects
# Re-estimate logit (same spec as above)
logit_ps2 = sm.Logit(
    data_mte['dschool'], 
    sm.add_constant(data_mte[model_vars].astype(float))
).fit(disp=False)

# Predict original linear index
data_mte['xb_orig_idx'] = logit_ps2.predict(
    sm.add_constant(data_mte[model_vars].astype(float)), 
    which='linear'
)

# Counterfactual: move everyone 0.1km closer, floor at zero
data_mte['kmsmp_policy'] = np.maximum(data_mte['kmsmp'] - 0.1, 0)

# Swap out kmsmp contribution only (INT_* left unchanged, as in Stata)
kmsmp_coef = logit_ps2.params['kmsmp']
data_mte['xb_policy_idx'] = (data_mte['xb_orig_idx']
                              - kmsmp_coef * data_mte['kmsmp']
                              + kmsmp_coef * data_mte['kmsmp_policy'])

# Counterfactual propensity score
data_mte['ps_policy'] = 1 / (1 + np.exp(-data_mte['xb_policy_idx']))

# Verify direction: ps_policy should be >= ps_manual for everyone
# since reducing distance increases probability of schooling
print(data_mte[['ps_manual', 'ps_policy', 'kmsmp']].head(10))
print(f"kmsmp coefficient: {kmsmp_coef:.6f}")

# Identify shifted individuals
data_mte['shifted'] = (
    (data_mte['dschool'] == 0) &
    (data_mte['ps_policy'] > data_mte['ps_manual'])
).astype(int)

print(data_mte['shifted'].value_counts())
print("PRTE:")
print(data_mte.loc[data_mte['shifted'] == 1, '_margin'].describe())
