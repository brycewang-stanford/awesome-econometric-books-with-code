# ---- Baselines estimates without regularization
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.linear_model import Lasso, LassoCV, Ridge, RidgeCV, ElasticNetCV
from sklearn.model_selection import KFold

data = pd.read_csv("data/Farrell_2015.csv")

# ---- Baselines estimates without regularization
# Experimental sample (NSW)
data[data['nsw'] == 1]['treat'].value_counts().reset_index()

# ---- Baselines estimates without regularization
# Observational sample (PSID)
data[data['nsw'] == 0]['treat'].value_counts().reset_index()

# ---- Baselines estimates without regularization
nsw  = data[data['nsw'] == 1]
model_exp = smf.ols('y ~ treat', data=nsw).fit()
print(model_exp.get_robustcov_results(cov_type='HC1').summary())

# ---- Baselines estimates without regularization
psid = data[data['nsw'] == 0].copy()

covariates              = [f"v{i}" for i in range(3,  13)]
continuous_interactions = [f"v{i}" for i in range(13, 35)]
dummy_interactions      = [f"v{i}" for i in range(35, 49)]
polynomials             = [f"v{i}" for i in range(49, 174)]

all_vars = covariates + continuous_interactions + dummy_interactions + polynomials

# Prepare matrices for sklearn (requires array input)
X = psid[all_vars].values
y = psid['y'].values

# ---- Baselines estimates without regularization
model_naive = smf.ols('y ~ treat', data=psid).fit()
print(model_naive.get_robustcov_results(cov_type='HC1').summary())

# ---- Baselines estimates without regularization
exclude = ['v3', 'v4', 'v8', 'v9']
vars_filtered = [v for v in all_vars if v not in exclude]
fml_all = 'y ~ treat + ' + ' + '.join(vars_filtered)
model_all = smf.ols(fml_all, data=psid).fit()

print(model_all.get_robustcov_results(cov_type='HC1').summary())

# ---- Lasso Selection (with an arbitrary penalty)
# Lasso selection with lambda value of 10
lasso_10 = Lasso(alpha=10, max_iter=10000)
lasso_10.fit(X, y)

nonzero_10 = lasso_10.coef_ != 0
print(f"Number of selected covariates: {nonzero_10.sum()}")

# ---- Lasso Selection (with an arbitrary penalty)
selected_10 = np.array(all_vars)[nonzero_10]
for v, c in zip(selected_10, lasso_10.coef_[nonzero_10]):
    print(f"{v}: {c:.4f}")

# ---- Lasso Selection (with an arbitrary penalty)
# Selecting an arbitrary penalty of 1000
lasso_1000 = Lasso(alpha=1000, max_iter=10000)
lasso_1000.fit(X, y)

nonzero_1000 = lasso_1000.coef_ != 0
print(f"Number of selected covariates: {nonzero_1000.sum()}")

selected_1000 = np.array(all_vars)[nonzero_1000]
for v, c in zip(selected_1000, lasso_1000.coef_[nonzero_1000]):
    print(f"{v}: {c:.4f}")

# ---- Lasso Selection (with an arbitrary penalty)
grid = np.logspace(-1, 6, 100)
coefs = []
for alpha in grid:
    lasso = Lasso(alpha=alpha, max_iter=10000)
    lasso.fit(X, y)
    coefs.append(lasso.coef_)

coefs = np.array(coefs)

plt.figure(figsize=(8, 5))
for i in range(coefs.shape[1]):
    plt.plot(np.log(grid), coefs[:, i], color=plt.cm.Purples(0.6), alpha=0.5)

plt.xlabel(r'$\ln(\lambda)$')
plt.ylabel('Coefficients')
plt.tight_layout()
plt.show()

# ---- Choosing \(\lambda\) by Cross-Validation
kf = KFold(n_splits=10, shuffle=True, random_state=1213)
cv_lasso = LassoCV(cv=kf, max_iter=10000, random_state=1213)
cv_lasso.fit(X, y)

print(f"Selected lambda: {cv_lasso.alpha_:.4f}")

nonzero_cv = cv_lasso.coef_ != 0
selected_cv = np.array(all_vars)[nonzero_cv]
print(f"Number of selected covariates: {nonzero_cv.sum()}")
for v, c in zip(selected_cv, cv_lasso.coef_[nonzero_cv]):
    print(f"{v}: {c:.4f}")

# ---- Choosing \(\lambda\) by Cross-Validation
alphas    = cv_lasso.alphas_
mean_mse  = cv_lasso.mse_path_.mean(axis=1)
std_mse   = cv_lasso.mse_path_.std(axis=1)

plt.figure(figsize=(8, 5))
plt.plot(np.log(alphas), mean_mse, color='red', linestyle='--', label='Mean MSE')
plt.fill_between(np.log(alphas), mean_mse - std_mse, mean_mse + std_mse,
                 color='grey', alpha=0.3, label='± Std. Dev.')
plt.axvline(np.log(cv_lasso.alpha_), color='blue', linestyle='--', label='Selected λ')
plt.xlabel(r'$\ln(\lambda)$')
plt.ylabel('Mean Squared Error')
plt.legend()
plt.tight_layout()
plt.show()

# ---- Post-Lasso Estimation
fml_postlasso = 'y ~ treat + ' + ' + '.join(selected_cv)
model_postlasso = smf.ols(fml_postlasso, data=psid).fit()
print(model_postlasso.get_robustcov_results(cov_type='HC1').summary())

# ---- Sensitivity to Tuning Choices
kf2 = KFold(n_splits=10, shuffle=True, random_state=121316)
cv_lasso2 = LassoCV(cv=kf2, max_iter=10000, random_state=121316)
cv_lasso2.fit(X, y)

nonzero_cv2 = cv_lasso2.coef_ != 0
print(f"Selected lambda: {cv_lasso2.alpha_:.4f}")
print(f"Number of selected covariates: {nonzero_cv2.sum()}")

# ---- Sensitivity to Tuning Choices
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri

ro.r('library(hdm)')

# Convert X to R matrix via numpy2ri
with ro.conversion.localconverter(ro.default_converter + numpy2ri.converter):
    ro.globalenv['X_r'] = ro.conversion.py2rpy(X.astype(float))
    ro.globalenv['y_r'] = ro.conversion.py2rpy(y.astype(float))

res_plugin  = ro.r('rlasso(X_r, y_r, post=FALSE)')
coef_plugin = np.array(res_plugin.rx2('coefficients'))[1:]
nonzero_plugin  = coef_plugin != 0
selected_plugin = np.array(all_vars)[nonzero_plugin]

print(f"Number of selected covariates (plug-in): {nonzero_plugin.sum()}")

# ---- Sensitivity to Tuning Choices
selected_cv2  = np.array(all_vars)[nonzero_cv2]
all_selected  = sorted(set(selected_cv) | set(selected_cv2) | set(selected_plugin))

comparison = pd.DataFrame({
    'Variable': all_selected,
    'CV_seed1': [int(v in selected_cv)     for v in all_selected],
    'CV_seed2': [int(v in selected_cv2)    for v in all_selected],
    'Plugin':   [int(v in selected_plugin) for v in all_selected]
})
print(comparison.to_string(index=False))

# ---- Ridge Regression
kf = KFold(n_splits=10, shuffle=True, random_state=1234)
grid = np.logspace(-1, 8, 100)
cv_ridge = RidgeCV(alphas=grid, cv=kf)
cv_ridge.fit(X, y)

print(f"Selected lambda: {cv_ridge.alpha_:.4f}")
print(f"Number of nonzero coefficients: {(cv_ridge.coef_ != 0).sum()}")

# ---- Ridge Regression
grid_plot = np.logspace(-1, 8, 100)
coefs_ridge = []
for alpha in grid_plot:
    ridge = Ridge(alpha=alpha)
    ridge.fit(X, y)
    coefs_ridge.append(ridge.coef_)

coefs_ridge = np.array(coefs_ridge)

plt.figure(figsize=(8, 5))
for i in range(coefs_ridge.shape[1]):
    plt.plot(np.log(grid_plot), coefs_ridge[:, i], color=plt.cm.Reds(0.6), alpha=0.3)

plt.xlabel(r'$\ln(\lambda)$')
plt.ylabel('Coefficients')
plt.tight_layout()
plt.show()

# ---- Ridge Regression
kf = KFold(n_splits=10, shuffle=True, random_state=12131627)
alphas_en = [1, 0.75, 0.5, 0]

from sklearn.model_selection import cross_val_score

results_en = []
for a in alphas_en:
    if a == 0:
        cv_fit = RidgeCV(alphas=np.logspace(-1, 8, 100), cv=kf)
        cv_fit.fit(X, y)
        lam     = cv_fit.alpha_
        nonzero = (cv_fit.coef_ != 0).sum()
        # Compute MSE using the selected lambda
        from sklearn.linear_model import Ridge
        ridge_best = Ridge(alpha=lam)
        mse_scores = -cross_val_score(ridge_best, X, y, cv=kf,
                                      scoring='neg_mean_squared_error')
        min_mse = mse_scores.mean()
    else:
        cv_fit = ElasticNetCV(l1_ratio=a, cv=kf, max_iter=10000,
                              random_state=12131627)
        cv_fit.fit(X, y)
        lam     = cv_fit.alpha_
        nonzero = (cv_fit.coef_ != 0).sum()
        min_mse = cv_fit.mse_path_.mean(axis=1).min()
    results_en.append({'alpha': a, 'lambda': lam,
                       'min_mse': min_mse, 'nonzero': nonzero})

comparison_fit = pd.DataFrame(results_en)
print(comparison_fit)

# ---- Introduction
import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LassoCV
from sklearn.model_selection import KFold
from doubleml import DoubleMLData, DoubleMLPLR

data = pd.read_stata("data/Belloni_et_al_2014.dta")
data = data[(data['year'] >= 85) & (data['year'] <= 97) & (data['statenum'] != 9)].copy()
data = data.sort_values(['statenum', 'year']).reset_index(drop=True)

# ---- Introduction
data[[c for c in data.columns if c.startswith('lpc')]].describe()

# ---- Introduction
data['trend'] = (data['year'] - 85) / 12
data['xxincome'] = data['xxincome'] / 100
data['xxpover']  = data['xxpover']  / 100
data['xxafdc15'] = data['xxafdc15'] / 10000
data['xxbeer']   = data['xxbeer']   / 100

xx_vars = ['xxprison','xxpolice','xxunemp','xxincome','xxpover','xxafdc15','xxgunlaw','xxbeer']

new_cols = {}
for x in xx_vars:
    grp = data.groupby('statenum')[x]
    new_cols[f'D{x}']   = grp.diff()
    new_cols[f'D{x}2']  = grp.diff()**2
    new_cols[f'L{x}']   = grp.shift(1)
    new_cols[f'L{x}2']  = grp.shift(1)**2
    new_cols[f'M{x}']   = grp.transform('mean')
    new_cols[f'M{x}2']  = grp.transform('mean')**2
    new_cols[f'{x}0']   = grp.transform('first')
    new_cols[f'{x}02']  = grp.transform('first')**2

data = pd.concat([data, pd.DataFrame(new_cols, index=data.index)], axis=1)

# Difference interactions
Dxx = [f'D{x}' for x in xx_vars]
DxxInt = []
for ii, c1 in enumerate(Dxx):
    for c2 in Dxx[:ii]:
        nm = f'{c1}X{c2}'
        data[nm] = data[c1] * data[c2]
        DxxInt.append(nm)

# Initial differences and squared
for x in xx_vars:
    data[f'D{x}0']  = data.groupby('statenum')[f'D{x}'].transform(
        lambda s: s.iloc[1] if len(s) > 1 else np.nan)
    data[f'D{x}02'] = data[f'D{x}0']**2

Dxx0  = [f'D{x}0'  for x in xx_vars]
Dxx02 = [f'D{x}02' for x in xx_vars]
Lxx   = [f'L{x}'   for x in xx_vars]
Lxx2  = [f'L{x}2'  for x in xx_vars]
Mxx   = [f'M{x}'   for x in xx_vars]
Mxx2  = [f'M{x}2'  for x in xx_vars]
xx0   = [f'{x}0'   for x in xx_vars]
xx02  = [f'{x}02'  for x in xx_vars]
Dxx2  = [f'D{x}2'  for x in xx_vars]

# Trend interactions for all inputs
biglist = Dxx + Dxx2 + DxxInt + Lxx + Lxx2 + Mxx + Mxx2 + xx0 + xx02 + Dxx0 + Dxx02
IntT = []
for col in biglist:
    data[f'{col}Xt']  = data[col] * data['trend']
    data[f'{col}Xt2'] = data[col] * data['trend']**2
    IntT += [f'{col}Xt', f'{col}Xt2']
shared = biglist + IntT

# Crime-specific controls and outcome/treatment first differences
AllControls = {}
for name in ['viol','prop','murd']:
    src = f'efa{name}'
    lpc = f'lpc_{name}'

    data[f'D{name}']    = data.groupby('statenum')[src].diff()
    data[f'Dy{name}']   = data.groupby('statenum')[lpc].diff()
    data[f'{name}0']    = data.groupby('statenum')[src].transform('first')
    data[f'D{name}0']   = data.groupby('statenum')[f'D{name}'].transform(
        lambda s: s.iloc[1] if len(s) > 1 else np.nan)
    data[f'{name}02']   = data[f'{name}0']**2
    data[f'D{name}02']  = data[f'D{name}0']**2

    # Trend interactions for crime-specific initial levels
    for base, sq in [(f'{name}0', f'{name}02'),
                     (f'D{name}0', f'D{name}02')]:
        data[f'{base}Xt']  = data[base] * data['trend']
        data[f'{base}Xt2'] = data[base] * data['trend']**2
        data[f'{sq}Xt']    = data[sq]   * data['trend']
        data[f'{sq}Xt2']   = data[sq]   * data['trend']**2

    crime_vars = [
        f'{name}0',    f'{name}0Xt',    f'{name}0Xt2',
        f'{name}02',   f'{name}02Xt',   f'{name}02Xt2',
        f'D{name}0',   f'D{name}0Xt',   f'D{name}0Xt2',
        f'D{name}02',  f'D{name}02Xt',  f'D{name}02Xt2'
    ]
    AllControls[name] = crime_vars + shared

AllViol = AllControls['viol']
AllProp = AllControls['prop']
AllMurd = AllControls['murd']

# Year dummies
data = pd.get_dummies(data, columns=['year'], prefix='yr', drop_first=True)
year_cols = [c for c in data.columns if c.startswith('yr_')]

# Drop rows with missing key variables
data = data.dropna(subset=['Dyviol','Dviol','Dyprop','Dprop','Dymurd','Dmurd']
                   ).reset_index(drop=True)

def get_controls_mat(df, allvars):
    cols = [c for c in allvars if c in df.columns]
    return df[cols].astype(float).values

# Helper for OLS with clustered SE
def ols_clustered(y, X, clusters):
    model = sm.OLS(y, sm.add_constant(X)).fit(
        cov_type='cluster', cov_kwds={'groups': clusters})
    return model

# ---- Introduction
statenum = data['statenum'].values
yv = data['Dyviol'].values
Dv = data['Dviol'].values

# (a) No controls, year dummies only
Xa  = np.column_stack([Dv, data[year_cols].values])
m_a = ols_clustered(yv, Xa, statenum)
print(f"No controls - coef: {m_a.params[1]:.4f}  SE: {m_a.bse[1]:.4f}")

# (b) All controls
Xyd = get_controls_mat(data, AllViol)
Xb  = np.column_stack([Dv, Xyd])
m_b = ols_clustered(yv, Xb, statenum)
print(f"All controls - coef: {m_b.params[1]:.4f}  SE: {m_b.bse[1]:.4f}")

# ---- Post Double Selection Lasso
np.random.seed(123)
kf = KFold(n_splits=10, shuffle=True, random_state=123)

Xyd = get_controls_mat(data, AllViol)

# Residualise by year FE
Xyr = data[year_cols].astype(float).values
r_y = yv - sm.OLS(yv, sm.add_constant(Xyr)).fit().predict()
r_d = Dv - sm.OLS(Dv, sm.add_constant(Xyr)).fit().predict()

# Step 1: Lasso for outcome
cv_y  = LassoCV(cv=kf, max_iter=10000, random_state=123)
cv_y.fit(Xyd, r_y)
sel_y = np.where(cv_y.coef_ != 0)[0]
print(f"Controls selected for outcome: {len(sel_y)}")

# Step 2: Lasso for treatment
cv_d  = LassoCV(cv=kf, max_iter=10000, random_state=123)
cv_d.fit(Xyd, r_d)
sel_d = np.where(cv_d.coef_ != 0)[0]
print(f"Controls selected for treatment: {len(sel_d)}")

# Step 3: Union + final OLS
sel_union = np.union1d(sel_y, sel_d)
print(f"Union: {len(sel_union)}")

X_sel = np.column_stack([Dv, Xyd[:, sel_union], Xyr])
m_pds = ols_clustered(yv, X_sel, statenum)
print(f"Post-double selection - coef: {m_pds.params[1]:.4f}  SE: {m_pds.bse[1]:.4f}")

# ---- Post Double Selection Lasso
import hdmpy

# Residualise by year FE first (equivalent to I3 in R)
Xyr = data[year_cols].astype(float).values
yv_r = yv - sm.OLS(yv, sm.add_constant(Xyr)).fit().predict()
Dv_r = Dv - sm.OLS(Dv, sm.add_constant(Xyr)).fit().predict()

# Run rlassoEffect on residualised outcome and treatment
result = hdmpy.rlassoEffect(
    x      = Xyd,
    y      = yv_r,
    d      = Dv_r,
    method = 'double selection'
)
print(f"Coefficient: {result['alpha']:.4f}")
print(f"SE:          {float(result['se']):.4f}")

# ---- Double-Debiased Machine Learning
np.random.seed(121316)
from sklearn.linear_model import LassoCV
from sklearn.model_selection import KFold

n      = len(data)
folds  = np.random.choice(np.tile(np.arange(1, 11), n // 10 + 1)[:n],
                           size=n, replace=False)

Xyd        = get_controls_mat(data, AllViol)
Xyr        = data[year_cols].astype(float).values
X_full     = np.column_stack([Xyr, Xyd])   # year dummies always included

yv         = data['Dyviol'].values.astype(float)
Dv         = data['Dviol'].values.astype(float)

Ytilde = np.zeros(n)
Dtilde = np.zeros(n)

for fold in range(1, 11):
    train = folds != fold
    test  = folds == fold

    X_train = X_full[train]
    X_test  = X_full[test]

    # Outcome model on training fold
    cv_y = LassoCV(cv=10, max_iter=10000)
    cv_y.fit(X_train, yv[train])
    Ytilde[test] = yv[test] - cv_y.predict(X_test)

    # Treatment model on training fold
    cv_d = LassoCV(cv=10, max_iter=10000)
    cv_d.fit(X_train, Dv[train])
    Dtilde[test] = Dv[test] - cv_d.predict(X_test)

# ---- Double-Debiased Machine Learning
# Final DDML estimate
m_ddml = sm.OLS(Ytilde, sm.add_constant(Dtilde)).fit(cov_type='cluster',
                                                       cov_kwds={'groups': statenum})
print(f"DDML coef: {m_ddml.params[1]:.4f}  SE: {m_ddml.bse[1]:.4f}")

# ---- Double-Debiased Machine Learning
np.random.seed(1213)
data2 = data.dropna(subset=AllViol).copy()
data2['Dyviol2'] = (data2['Dyviol'].values -
    sm.OLS(data2['Dyviol'].values,
           sm.add_constant(data2[year_cols].astype(float).values)).fit().predict())
data2['Dviol2']  = (data2['Dviol'].values -
    sm.OLS(data2['Dviol'].values,
           sm.add_constant(data2[year_cols].astype(float).values)).fit().predict())

avail_viol = [c for c in AllViol if c in data2.columns]
dml_data = DoubleMLData(
    data2[['Dyviol2','Dviol2'] + avail_viol].astype(float),
    y_col  = 'Dyviol2',
    d_cols = 'Dviol2'
)


dml_split = DoubleMLPLR(dml_data, ml_l=LassoCV(cv=5, max_iter=10000),
                         ml_m=LassoCV(cv=5, max_iter=10000),
                         n_folds=10, score='partialling out')
dml_split.fit()
print(dml_split.summary)

# ---- Bringing things together
np.random.seed(121316)

crimes  = ['viol', 'prop', 'murd']
AllCtrl = {'viol': AllViol, 'prop': AllProp, 'murd': AllMurd}
results = []

for crime in crimes:
    Dy  = data[f'Dy{crime}'].values.astype(float)
    D   = data[f'D{crime}'].values.astype(float)
    Xyd = get_controls_mat(data, AllCtrl[crime])
    Xyr = data[year_cols].astype(float).values

    # (a) No controls
    m_a    = ols_clustered(Dy, np.column_stack([D, Xyr]), statenum)
    coef_a = m_a.params[1]

    # (b) All controls
    m_b    = ols_clustered(Dy, np.column_stack([D, Xyd, Xyr]), statenum)
    coef_b = m_b.params[1]

    # (c) Post-double selection via hdmpy
    ry = Dy - sm.OLS(Dy, sm.add_constant(Xyr)).fit().predict()
    rd = D  - sm.OLS(D,  sm.add_constant(Xyr)).fit().predict()
    res_pds = hdmpy.rlassoEffect(x=Xyd, y=ry, d=rd, method='double selection')
    coef_p  = res_pds['alpha']

    # (d) DDML with cross-fitting via DoubleMLPLR
    data2_i = data.dropna(subset=AllCtrl[crime]).copy()
    avail   = [c for c in AllCtrl[crime] if c in data2_i.columns]
    Xyr_i   = data2_i[year_cols].astype(float).values
    data2_i[f'Dy{crime}2'] = (data2_i[f'Dy{crime}'].values -
        sm.OLS(data2_i[f'Dy{crime}'].values,
               sm.add_constant(Xyr_i)).fit().predict())
    data2_i[f'D{crime}2']  = (data2_i[f'D{crime}'].values -
        sm.OLS(data2_i[f'D{crime}'].values,
               sm.add_constant(Xyr_i)).fit().predict())
    dml_data = DoubleMLData(
        data2_i[[f'Dy{crime}2', f'D{crime}2'] + avail].astype(float),
        y_col  = f'Dy{crime}2',
        d_cols = f'D{crime}2'
    )
    m_d = DoubleMLPLR(dml_data,
                      ml_l=LassoCV(cv=5, max_iter=100000),
                      ml_m=LassoCV(cv=5, max_iter=100000),
                      n_folds=10, score='partialling out')
    m_d.fit()
    coef_d = float(m_d.coef[0])

    results.append({'crime':        crime,
                    'no_controls':  round(coef_a, 3),
                    'all_controls': round(coef_b, 3),
                    'post_double':  round(coef_p, 3),
                    'ddml':         round(coef_d, 3)})

print(pd.DataFrame(results).to_string(index=False))

# ---- Code Call-out 9.4: Causal Forests with an RCT
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from econml.grf import CausalForest
import shap

data = pd.read_stata("data/Oreopoulos_2011.dta")
print("Number of resumes:", len(data))

# ---- Code Call-out 9.4: Causal Forests with an RCT
print(data['canadian_name'].value_counts())

# ---- Code Call-out 9.4: Causal Forests with an RCT
data['Y'] = data['callback'] * 100
data['D'] = data['canadian_name']

X_vars = ['female', 'ba_quality', 'extracurricular_skills', 'language_skills',
          'ma', 'same_exp', 'exp_highquality', 'reference', 'accreditation', 'legal']

Y = data['Y'].values
D = data['D'].values
X = data[X_vars].values

# ---- Code Call-out 9.4: Causal Forests with an RCT
Xreg = sm.add_constant(np.column_stack([D, X]))
m_ols = sm.OLS(Y, Xreg).fit(cov_type='HC1')
print(m_ols.summary().tables[1])

# ---- Code Call-out 9.4: Causal Forests with an RCT
data['D_female'] = data['female'] * data['D']
data['D_ba']     = data['ba_quality'] * data['D']

X_interact = sm.add_constant(np.column_stack([
    data['D'].values, data['D_female'].values, data['D_ba'].values,
    data[X_vars].values
]))

m_interact = sm.OLS(Y, X_interact).fit(cov_type='HC1')
print(m_interact.summary().tables[1])

# ---- Code Call-out 9.4: Causal Forests with an RCT
np.random.seed(1213)
cf = CausalForest(
    n_estimators = 2000,
    honest       = True,
    inference    = True,
    random_state = 123
)
cf.fit(X, D, Y)

# Individual treatment effects and confidence intervals
tau_hat, tau_lb, tau_ub = cf.predict(X, interval=True, alpha=0.05)
tau_hat = tau_hat.flatten()
tau_lb  = tau_lb.flatten()
tau_ub  = tau_ub.flatten()
tau_se  = (tau_ub - tau_lb) / (2 * 1.96)

# ---- Code Call-out 9.4: Causal Forests with an RCT
plt.figure(figsize=(8, 5))
plt.hist(tau_hat, bins=30, color='lightblue', edgecolor='navy', alpha=0.8)
plt.axvline(np.mean(tau_hat), color='red', linestyle='dashed', linewidth=1.5,
            label=f'ATE = {np.mean(tau_hat):.2f}')
plt.xlabel('Estimated Treatment Effect (percentage points)')
plt.ylabel('Frequency')
plt.legend()
plt.tight_layout()
plt.show()

# ---- Code Call-out 9.4: Causal Forests with an RCT
order = np.argsort(tau_hat)
idx   = np.arange(len(tau_hat))

plt.figure(figsize=(10, 5))
plt.vlines(idx, tau_lb[order], tau_ub[order],
           color='tomato', alpha=0.08, linewidth=0.5)
plt.scatter(idx, tau_hat[order], color='navy', s=2, marker='o', alpha=0.6)
plt.axhline(0, linestyle='dashed', color='black', linewidth=0.8)
plt.xlabel('Data Point Index (Ordered by Effect Size)')
plt.ylabel('$\\Delta$ Callback Rate')
plt.tight_layout()
plt.show()

# ---- Code Call-out 9.4: Causal Forests with an RCT
gate_ba0 = np.mean(tau_hat[data['ba_quality'].values == 0])
gate_ba1 = np.mean(tau_hat[data['ba_quality'].values == 1])
print(f"GATE (Low BA quality):  {gate_ba0:.3f}")
print(f"GATE (High BA quality): {gate_ba1:.3f}")

plt.figure(figsize=(8, 5))
plt.hist(tau_hat[data['ba_quality'].values == 1], bins=30,
         color='red', alpha=0.5, edgecolor='darkred', label='High BA Quality')
plt.hist(tau_hat[data['ba_quality'].values == 0], bins=30,
         color='blue', alpha=0.5, edgecolor='navy', label='Low BA Quality')
plt.xlabel('Treatment Effect (percentage points)')
plt.ylabel('Frequency')
plt.legend()
plt.tight_layout()
plt.show()

# ---- Variable Importance
vi = cf.feature_importances_

vi_df = pd.DataFrame({'Variable': X_vars, 'Importance': vi})
vi_df = vi_df.sort_values('Importance', ascending=True)

plt.figure(figsize=(8, 5))
plt.barh(vi_df['Variable'], vi_df['Importance'], color='steelblue')
plt.xlabel('Variable Importance')
plt.tight_layout()
plt.show()

# ---- SHAP Values
# Use a SHAP TreeExplainer on the underlying forest
explainer  = shap.TreeExplainer(cf)
shap_vals  = explainer.shap_values(X)

plt.figure(figsize=(8, 6))
shap.summary_plot(shap_vals, X, feature_names=X_vars,
                  plot_type='dot', show=False)
plt.tight_layout()
plt.show()
