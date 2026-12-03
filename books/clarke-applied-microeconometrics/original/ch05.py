# ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
import pandas as pd
data = pd.read_csv("data/Finkelstein_et_al_2012.csv")
# Rename variables
data = data.rename(columns={'er_any_12m': 'Y', 'ohp_all_ever_survey': 'D',
                            'treatment': 'Z'})
data = data.dropna()

# ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
import statsmodels.api as sm
itt_model = sm.WLS.from_formula(data = data,
                                formula = "Y ~ Z + ddddraw_sur_2 + ddddraw_sur_3 + ddddraw_sur_4" +
                                "+ ddddraw_sur_5 + ddddraw_sur_6 + ddddraw_sur_7 + dddnumhh_li_2" +
                                "+ dddnumhh_li_3 + ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2" +
                                "+ ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 + ddddraXnum_6_2" +
                                " + ddddraXnum_7_2",
                                weights = data['weight_12m']).fit()

itt_model.get_robustcov_results(cov_type = 'cluster',
                                groups = data['household_id']).summary()

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
first = sm.WLS.from_formula(data = data,
                            formula = "D ~ Z + ddddraw_sur_2 + ddddraw_sur_3 " +
                            "+ ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 " +
                            "+ ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 + " +
                            "ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2" +
                            "+ ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2" +
                            " + ddddraXnum_6_2 + ddddraXnum_7_2",
                            weights = data['weight_12m']).fit()

first.get_robustcov_results(cov_type = 'cluster',
                                groups = data['household_id']).summary()

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
data['D_hat'] = first.fittedvalues

second = sm.WLS.from_formula(data = data,
                            formula = "Y ~ D_hat + ddddraw_sur_2 + ddddraw_sur_3 " +
                            "+ ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 " +
                            "+ ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 + " +
                            "ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2" +
                            "+ ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2" +
                            " + ddddraXnum_6_2 + ddddraXnum_7_2",
                            weights = data['weight_12m']).fit()

second.get_robustcov_results(cov_type = 'cluster',
                                groups = data['household_id']).summary()

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
from linearmodels.iv import IV2SLS
IV2SLS.from_formula(data = data,
                    formula = "Y ~ 1 + [D ~ Z] + ddddraw_sur_2 + ddddraw_sur_3 " +
                    "+ ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 " +
                    "+ ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 + " +
                    "ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2" +
                    "+ ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2" +
                    " + ddddraXnum_6_2 + ddddraXnum_7_2",
                    weights = data['weight_12m']).fit(cov_type = 'clustered',
                                                      clusters = data['household_id'])

# ---- 2SLS as the Reduced Form Divided by the First Stage: Indirect Least Squares
itt_model.params['Z'] / first.params['Z']

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
print("The 2SLS estimate is: " + str(IV2SLS.from_formula(data = data, 
                    formula = "Y ~ 1 + [D ~ Z]").fit().params['D']))

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
YZ1 = data[data['Z']==1]['Y'].mean()
YZ0 = data[data['Z']==0]['Y'].mean()

DZ1 = data[data['Z']==1]['D'].mean()
DZ0 = data[data['Z']==0]['D'].mean()

print("The Wald estimate is: " + str((YZ1-YZ0)/(DZ1-DZ0)))

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
CovYZ = data[['Y', 'Z']].cov().iloc[0,1]

CovDZ = data[['D', 'Z']].cov().iloc[0,1]

print("The IV estimate is: " + str(CovYZ/CovDZ))

# ---- Code Call-out 5.2: Characterising Compliers
import pandas as pd
data = pd.read_csv("data/Clingingsmith_et_al_2009.csv")

# ---- Code Call-out 5.2: Characterising Compliers
data = data[['success', 'hajj2006', 'female', 'age', 'urban', 'literate']]

# ---- Code Call-out 5.2: Characterising Compliers
data = data.rename(columns={'success': 'Z', 'hajj2006': 'D'})

# ---- Code Call-out 5.2: Characterising Compliers
import statsmodels.api as sm

# First stage regression
first_stage = sm.OLS(data['D'], sm.add_constant(data['Z'])).fit()
print(first_stage.summary())
print("Rate of Hajj among individuals who are successful in the visa:")
print(first_stage.params['const'] + first_stage.params['Z'])

# ---- Covariate Means
data['illiterate'] = 1 - data['literate']
data['rural'] = 1 - data['urban']

# ---- Covariate Means
vars_list = ['age', 'female', 'illiterate', 'urban', 'rural']
stat_df = data[vars_list].mean().to_frame(name='Full Sample')
stat_df['Compliers'] = None
print(stat_df)

# ---- Computing Abadie’s Kappa
# Estimate probit model
from statsmodels.discrete.discrete_model import Probit
mod1 = Probit(endog=data['Z'], 
              exog=data[['female','age','urban','literate']]).fit()

# Predict probabilities as probit model's fitted values
data['PrZ1'] = mod1.predict()
data['PrZ0'] = 1 - data['PrZ1']

# ---- Computing Abadie’s Kappa
data['Kappa'] = 1 - ( ( data['D'] * ( 1 - data['Z'] ) ) / 
                     data['PrZ0'] ) - ( ( ( 1 - data['D'] ) * data['Z'] ) / 
                     data['PrZ1'] )

# ---- Computing Abadie’s Kappa
import seaborn as sns
import matplotlib.pyplot as plt
sns.set_theme()

plt.hist(x = data['Kappa'])

plt.xlim(-1.5, 1.1)
plt.xlabel("Abadie's Kappa")

plt.tight_layout()
plt.show()

# ---- Computing Abadie’s Kappa
data[['PrZ0', 'PrZ1']].describe()

# ---- Covariate Means among compliers
# Complier's mean denominator
PrD1 = data['Kappa'].mean()


# Multiply each covariate by Kappa and take the mean, then divide by PrD1
vars_list = ['age', 'female', 'illiterate', 'urban', 'rural']
complier_means = data[vars_list].multiply(data['Kappa'], axis=0).mean() / PrD1

# Assign to stat_df
stat_df['Compliers'] = complier_means

print(stat_df)

# ---- Code Call-out 5.3: Average Causal Response Functions
import pandas as pd
import numpy as np
data = pd.read_stata("data/Bhalotra_Clarke_2020.dta")

# ---- Code Call-out 5.3: Average Causal Response Functions
for k in range(4, 12):
    data[f'fert{k}'] = np.where(data['fert'] >= k, 1, 0)

# ---- Code Call-out 5.3: Average Causal Response Functions
dataDHS = data[data['datasource'] == "DHS"].copy()

# ---- Code Call-out 5.3: Average Causal Response Functions
# Country code
dataDHS.loc[:,'num_cou'] = dataDHS.loc[:,'_cou'].astype('category')

# Contraceptive intent code
dataDHS.loc[:,'num_contracep_intent'] = dataDHS.loc[:,'contracep_intent'].astype('category')

# Dummies for birth order
for i in dataDHS['bord'].astype('int').unique():
    dataDHS[f'bord{i}'] = np.where(dataDHS['bord'] == i, 1, 0)

# Dummies for mother's age
for i in sorted(dataDHS['motherage'].astype('int').unique()):
    dataDHS[f'mage{i}'] = np.where(dataDHS['motherage'] == i, 1, 0)

# Variables as factor
dataDHS['year_birth'] = dataDHS['year_birth'].astype('category')
dataDHS['age'] = dataDHS['age'].astype('category')

# Keep families with 3+ childs
dataDHS = dataDHS[dataDHS['three_plus'] == 1]

# ---- Code Call-out 5.3: Average Causal Response Functions
ACR = pd.DataFrame({'Child': range(4, 12), 'Point': np.nan, 'SE': np.nan, 'UB': np.nan, 'LB': np.nan})

# ---- Code Call-out 5.3: Average Causal Response Functions
import statsmodels.api as sm

for i in range(4, 12):
    # Formula for the regression
    mage_vars = ' + '.join([f'mage{j}' for j in range(1, 45)])
    formula = f'fert{i} ~ twin_three_fam + malec + C(num_cou) + C(year_birth) + C(age) + C(num_contracep_intent) + bord2 + {mage_vars} + agefirstbirth'
    
    # Non missing values data frame
    regdf_index = dataDHS.loc[:,[f'fert{i}', 'twin_three_fam', 'malec', 'num_cou',
                       'year_birth', 'age', 'num_contracep_intent', 'bord2',
                       'motherage', 'agefirstbirth', 'id', 
                       'sweight']].copy().dropna().index
    regdf = dataDHS[dataDHS.index.isin(regdf_index)]
    
    # Run the weighted regression
    model = sm.WLS.from_formula(formula, data = regdf,
                                weights = regdf['sweight']).fit()
    
    # Store coefficient for twin_three_fam
    ACR.loc[i-4, 'Point'] = model.params['twin_three_fam']
    
    # Calculate robust standard errors (clustered by id)
    clustered_se = model.get_robustcov_results(cov_type='cluster', 
                                               groups = regdf['id'])
    
    # Index of the relevant standard error
    se_index = model.params.index.get_loc('twin_three_fam')
    
    # Store standard error
    ACR.loc[i-4, 'SE'] = clustered_se.bse[se_index]
    
    # Confidence intervals
    ACR.loc[i-4, 'UB'] = ACR.loc[i-4, 'Point'] + 1.96 * ACR.loc[i-4, 'SE']
    ACR.loc[i-4, 'LB'] = ACR.loc[i-4, 'Point'] - 1.96 * ACR.loc[i-4, 'SE']

# ---- Code Call-out 5.3: Average Causal Response Functions
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()
sns.lineplot(data=ACR, x='Child', y='Point', color='blue')
sns.scatterplot(data=ACR, x='Child', y='Point', color='black')
plt.errorbar(ACR['Child'], ACR['Point'], yerr = 1.96 * ACR['SE'], fmt='o', 
             color='black', capsize=5)

# Add reference lines
plt.axhline(y=0, color='red', linestyle='--')

# Configure x-axis and y-axis limits
plt.xticks(ticks=range(4, 12), labels=[f'{i}+' for i in range(4, 12)])
plt.xlim(3.8, 11.2)
plt.ylim(0, 0.4)

# Labels and title
plt.xlabel('Number of Children')
plt.ylabel('Estimate')

# Show plot
plt.tight_layout()
plt.show()

# ---- Code Call-out 5.3: Average Causal Response Functions
dataNHIS = data[data['datasource'] == "NHIS"].copy()

# Dummies for controls

# Mother Age
aux = sorted(dataNHIS['motherage'].unique())
for i, val in enumerate(aux, start=1):
    dataNHIS[f'A_mage{i}'] = np.where(dataNHIS['motherage'] == val, 1, 0)

# Survey Year
aux = sorted(dataNHIS['surveyyear'].unique())
for i, val in enumerate(aux, start=1):
    dataNHIS[f'B_syear{i}'] = np.where(dataNHIS['surveyyear'] == val, 1, 0)

# Age Interview
aux = sorted(dataNHIS['ageinterview'].unique())
for i, val in enumerate(aux, start=1):
    dataNHIS[f'B_Bdate{i}'] = np.where(dataNHIS['ageinterview'] == val, 1, 0)

# Region
aux = sorted(dataNHIS['region'].unique())
for i, val in enumerate(aux, start=1):
    dataNHIS[f'B_region{i}'] = np.where(dataNHIS['region'] == val, 1, 0)

# Mother Race
aux = sorted(dataNHIS['motherrace'].unique())
for i, val in enumerate(aux, start=1):
    dataNHIS[f'B_mrace{i}'] = np.where(dataNHIS['motherrace'] == val, 1, 0)

# Child Sex (1 = Male, 2 = Female)
dataNHIS['childsex'] = np.where(dataNHIS['childsex'] == "1 Male", 1, 2)

# Keep if has at least three childs
dataNHIS = dataNHIS[dataNHIS['three_plus'] == 1]

# Keep relevant variables
dataNHIS = dataNHIS.filter(regex=r'fert|twin_three_fam|agefirstbirth|A_|B_|childsex|sweight|mid')

# Data frame to store results
ACR = pd.DataFrame({'Child': range(4, 12), 'Point': np.nan, 'SE': np.nan, 'UB': np.nan, 'LB': np.nan})

# Estimate
for i in range(4, 12):
    # Create auxiliary DataFrame and drop irrelevant fert columns
    aux = dataNHIS.copy()
    dropnames = [f'fert{j}' for j in range(4, 12) if j != i]
    aux = aux.drop(columns=dropnames)
    aux = aux.drop(columns=['fert'])  # Drop the fert column itself
    
    # List all column names except 'sWeight', 'mID', and the 'fert' column
    predictors = aux.columns.drop([f'fert{i}', 'sweight', 'mid'])
    
    # Build the formula manually
    fml = f'fert{i} ~ ' + ' + '.join(predictors)
    
    # Estimate the model using WLS
    model = sm.WLS.from_formula(fml, data=aux, weights=aux['sweight']).fit()
    
    # Store the coefficient for twin_three_fam
    ACR.loc[i-4, 'Point'] = model.params['twin_three_fam']
    
    # Calculate robust standard errors (clustered by mID)
    clustered_se = model.get_robustcov_results(cov_type='cluster', groups=aux['mid'])
    
    # Store the standard error for twin_three_fam
    coef_index = model.params.index.get_loc('twin_three_fam')
    ACR.loc[i-4, 'SE'] = clustered_se.bse[coef_index]
    
    # Confidence intervals
    ACR.loc[i-4, 'UB'] = ACR.loc[i-4, 'Point'] + 1.96 * ACR.loc[i-4, 'SE']
    ACR.loc[i-4, 'LB'] = ACR.loc[i-4, 'Point'] - 1.96 * ACR.loc[i-4, 'SE']

# Plot results
sns.set_theme()
sns.lineplot(data=ACR, x='Child', y='Point', color='blue')
sns.scatterplot(data=ACR, x='Child', y='Point', color='black')
plt.errorbar(ACR['Child'], ACR['Point'], yerr = 1.96 * ACR['SE'], fmt='o', 
             color='black', capsize=5)

# Add reference lines
plt.axhline(y=0, color='red', linestyle='--')

# Configure x-axis and y-axis limits
plt.xticks(ticks=range(4, 12), labels=[f'{i}+' for i in range(4, 12)])
plt.xlim(3.8, 11.2)
plt.ylim(-0.05, 0.8)

# Labels and title
plt.suptitle('Average Causal Response Function for Twin Birth')
plt.title('USA')
plt.xlabel('Number of Children')
plt.ylabel('Estimate')

# Show plot
plt.tight_layout()
plt.show()

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
import pandas as pd

df = pd.read_stata("data/Duflo_et_al_2024.dta")
df = df[df["e2_testtaker"] == 1].copy()

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
from linearmodels.iv import IV2SLS

# Select needed columns 
needed = [
    'e2_engmath_ASER_theta',
    'female',
    'strata',
    'tarl',
    'anytreat',
    'schcode'
]

# Drop rows with any NA in needed columns
df_clean = df.dropna(subset=needed)


model_iv = IV2SLS.from_formula(
    'e2_engmath_ASER_theta ~ 1 + female + C(strata) + [tarl ~ anytreat]',
    data=df_clean
).fit(
    cov_type='clustered',
    clusters=df_clean['schcode']
)

print(f"2SLS estimate of tarl: {model_iv.params['tarl']:.5f}")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
df['Z1'] = df['anytreat'] * df['female']
df['Z2'] = df['anytreat'] * (1 - df['female'])

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
vars_iv2 = ['e2_engmath_ASER_theta', 'female', 'tarl', 'Z1', 'Z2', 'schcode']
df_iv2 = df.dropna(subset=vars_iv2)

# Fit 2SLS model
model_iv2 = IV2SLS.from_formula(
    'e2_engmath_ASER_theta ~ 1 + female + [tarl ~ Z1 + Z2]',
    data=df_iv2
).fit(
    cov_type='clustered',
    clusters=df_iv2['schcode']
)

# Extract the coefficient on tarl
IV2SLS_est = model_iv2.params['tarl']
print(f"2SLS estimate of tarl: {IV2SLS_est:.5f}")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
# IV for female == 1
df_f1 = df[df['female'] == 1].dropna(subset=[
    'e2_engmath_ASER_theta', 'tarl', 'anytreat', 'schcode'
])
res_iv1 = IV2SLS.from_formula(
    'e2_engmath_ASER_theta ~ 1 + [tarl ~ anytreat]',
    data=df_f1
).fit(cov_type='clustered', clusters=df_f1['schcode'])
IV1 = res_iv1.params['tarl']

# IV for female == 0
df_f0 = df[df['female'] == 0].dropna(subset=[
    'e2_engmath_ASER_theta', 'tarl', 'anytreat', 'schcode'
])
res_iv2 = IV2SLS.from_formula(
    'e2_engmath_ASER_theta ~ 1 + [tarl ~ anytreat]',
    data=df_f0
).fit(cov_type='clustered', clusters=df_f0['schcode'])
IV2 = res_iv2.params['tarl']

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
import statsmodels.api as sm

# Drop any NaN in the columns of interest
df_fs = df.dropna(subset=['tarl', 'Z1', 'Z2', 'female'])

# First‐stage OLS
X = sm.add_constant(df_fs[['Z1', 'Z2', 'female']])
y = df_fs['tarl']
ols_fs = sm.OLS(y, X).fit()

# Predict Dhat for each row 
df_fs['Dhat'] = ols_fs.predict(X)

# Compute the variances by subgroup
V1 = df_fs.loc[df_fs['female'] == 1, 'Dhat'].var()
V2 = df_fs.loc[df_fs['female'] == 0, 'Dhat'].var()

print(f"V1 (female=1): {V1:.6f}")
print(f"V2 (female=0): {V2:.6f}")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
P1 = df['female'].mean()
P2 = 1 - P1
Vtot = P1 * V1 + P2 * V2
omega1 = P1 * V1 / Vtot
omega2 = P2 * V2 / Vtot

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
# Compute the weighted IV estimate
IVweighted = IV1 * omega1 + IV2 * omega2

print(f"Original 2SLS is {IV2SLS_est:.5f}")
print(f"Weighted IV is {IVweighted:.5f}")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
df = df.drop(columns=['Z1', 'Z2', 'Dhat'], errors='ignore')
i = 1
for s in df['strata'].unique():
    for w in [0, 1]:
        Xi = f"X{i}"
        df[Xi] = ((df['strata'] == s) & (df['female'] == w)).astype(int)
        Zi = f"Z{i}"
        df[Zi] = df[Xi] * df['anytreat']
        subset = df.loc[df[Xi] == 1, 'anytreat']
        if subset.nunique(dropna=True) <= 1:
            df.drop(columns=[Xi, Zi], inplace=True)
        i += 1
for col in ['X33', 'Z33', 'X34', 'Z34']:
    if col in df.columns:
        df.drop(columns=col, inplace=True)

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
import re

X_vars = [col for col in df.columns if re.fullmatch(r"X\d+", col)]
Z_vars = [col for col in df.columns if re.fullmatch(r"Z\d+", col)]

df_all = df.dropna(subset=['e2_engmath_ASER_theta', 'tarl', 'schcode'] + X_vars + Z_vars)

dep   = df_all['e2_engmath_ASER_theta']
exog  = sm.add_constant(df_all[X_vars])
endog = df_all['tarl']
instr = df_all[Z_vars]

from linearmodels.iv import IV2SLS as IV2SLS_class
model_iv_all = IV2SLS_class(dep, exog, endog, instr).fit(
    cov_type='clustered',
    clusters=df_all['schcode']
)
IV2SLS_est = model_iv_all.params['tarl']
print(f"2SLS estimate of tarl: {IV2SLS_est:.5f}")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
IV_list = {}
for var in X_vars:
    df_sub = df[df[var] == 1].dropna(subset=['e2_engmath_ASER_theta', 'tarl', 'anytreat', 'schcode'])
    res = IV2SLS_class.from_formula('e2_engmath_ASER_theta ~ 1 + [tarl ~ anytreat]', 
                                    data=df_sub).fit(cov_type='clustered', 
                                                     clusters=df_sub['schcode'])
    IV_list[var] = float(res.params['tarl'])

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
Z_vars = df.filter(regex=r"^Z\d+$").columns.tolist()
fs_vars = Z_vars + X_vars
df_fs = df.dropna(subset=fs_vars + ['tarl'])
X_fs = sm.add_constant(df_fs[fs_vars])
model_fs = sm.OLS(df_fs['tarl'], X_fs).fit()
df.loc[df_fs.index, 'Dhat'] = model_fs.predict(X_fs)
Vtot = 0
for var in X_vars:
    globals()[f"V{var}"] = df.loc[df[var] == 1, 'Dhat'].var()
    globals()[f"P{var}"] = df[var].mean()
    Vtot += globals()[f"P{var}"] * globals()[f"V{var}"]

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
IVweight = 0
omega    = 0

for suffix in X_vars:
    px = globals()[f"P{suffix}"]
    vx = globals()[f"V{suffix}"]
    iv = IV_list[suffix]
    omega_var = px * vx / Vtot
    omega    += omega_var
    IVweight += iv * omega_var

print(f"Confirming weights: {omega:9.5f}")
print(f"Original 2SLS is {IV2SLS_est:9.5f}")
print(f"Weighted IV is {IVweight:9.5f}")
