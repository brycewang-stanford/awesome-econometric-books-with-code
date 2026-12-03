# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import distance
from collections import Counter

# Load the data
df = pd.read_stata("data/Dehejia_Wahba_2002.dta")

# Create the necessary variables
df['age2']           = df['age']**2
df['age3']           = df['age']**3
df['education2']     = df['education']**2
df['educationXre74'] = df['education'] * df['re74']
df['unemp74']        = np.where(df['re74']==0, 0, 1)
df['unemp75']        = np.where(df['re75']==0, 0, 1)

# Subset to observational and experimental data sets
obs = df[(df['data_id']=='CPS1')|(df['treat']==1)].copy()

exp = df[(df['data_id']=='Dehejia-Wahba Sample')].copy()
exp = exp.apply(pd.to_numeric, errors='coerce')

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
import seaborn as sns
import statsmodels.api as sm

xvars = ['age', 'age2', 'age3', 'education', 'education2', 'married',
         'nodegree', 'black', 'hispanic', 're74', 're75', 'unemp74',
         'unemp75','educationXre74']
X = obs[xvars].copy()
#X = sm.add_constant(X)
y = obs['treat']
logit_model  = sm.Logit(y, X).fit()
obs.loc[:, 'pscore'] = logit_model.predict(X) 

print(obs['pscore'].describe())

#Examine propensity score output
sns.set(style="darkgrid")
sns.kdeplot(data=obs, x='pscore', hue='treat', fill=True, common_norm=False,bw_adjust=0.5)

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
sns.kdeplot(data=obs[obs.pscore>0.1], x='pscore', hue='treat',
            fill=True, common_norm=False,bw_adjust=0.5)

# ---- Nearest Neighbour Matching without Replacement
def nearest_neighbour(df, treat_col, pscore_col):
    """
    This function returns a matched control for each unit with treat_col==1.  
    To generate this matched control, it finds the closest unit with 
    treat_col==0 based on the variable indicated in pscore_col.  Once units
    are used as a matched control, they are removed from potential future
    controls (matching without replacement).
    """
    # Separate treatment and control groups
    treated = df[df[treat_col] == 1].copy()
    control = df[df[treat_col] == 0].copy()

    # Index for holding controls which have been previously used in match
    matched_pairs = []

    # Iterate through each treated unit and find matched control
    for idx, treat_row in treated.iterrows():
        # Compute the absolute differences between the treated unit and all control units
        control['distance'] = (control[pscore_col] - treat_row[pscore_col]).abs()
        
        # Find the control unit with the minimum distance
        closest_control_idx = control['distance'].idxmin()
        closest_control_row = control.loc[closest_control_idx]

        # Append the treated and control units as a matched pair
        matched_pairs.append((treat_row, closest_control_row))
        
        # Remove the matched control unit from the control group
        control = control.drop(closest_control_idx)

    # Combine the matched pairs back into a single DataFrame
    matched_treated = pd.DataFrame([t[0] for t in matched_pairs])
    matched_control = pd.DataFrame([t[1] for t in matched_pairs])

    matched_units_df = pd.concat([matched_treated, matched_control], ignore_index=True)
    return matched_units_df

matched_df = nearest_neighbour(obs.sort_values(['treat','pscore'],
                               ascending=[False,True]),'treat','pscore')
Ytreat   = matched_df[matched_df['treat'] == 1]['re78'].mean() 
Ycontrol = matched_df[matched_df['treat'] == 0]['re78'].mean()

print(f"Control mean {Ycontrol}.  Treatment mean {Ytreat}, ATT {Ytreat-Ycontrol}.")

# ---- Nearest Neighbour Matching without Replacement
def summarise_data(df, treat, y, avg_cols):
    """
    Calculate the difference of means for a specified column and the average 
    values for a list of columns.
    
    Parameters:
    df (pd.DataFrame): The input DataFrame.
    diff_mean_col (str): The name of the column for which to calculate the difference of means.
    avg_cols (list): A list of column names for which to calculate the average values.
    
    Returns:
    dict: A dictionary with the difference of means, number of controls and the average values.
    """
    # Calculate the difference of means for the specified column
    ATT = df[df[treat] == 1][y].mean()-df[df[treat] == 0][y].mean()

    # Calculate the average values for the specified columns
    avg_values = {col: df[col].mean() for col in avg_cols}

    # Calculate the number of control units in the data
    N_Y0 = len(df[df[treat] == 0].drop_duplicates())

    # Combine the results into a dictionary
    result = {
        'difference_of_means': ATT,
        'average_values': avg_values,
    'number_controls': N_Y0
    }

    return result

# ---- Nearest Neighbour Matching without Replacement
sumvars = ['age', 'education', 'married', 'nodegree', 'black',
         'hispanic', 're74', 're75', 'unemp74', 'unemp75']
matched_df = nearest_neighbour(obs.sort_values(['treat','pscore'],
                               ascending=[False,False]),'treat','pscore')
resultsHL = summarise_data(matched_df,'treat','re78',sumvars)
print(resultsHL['difference_of_means'])
print(resultsHL['average_values'])

# ---- Nearest Neighbour Matching without Replacement
matched_df = nearest_neighbour(obs.sort_values(['treat','pscore'],
                               ascending=[False,True]),'treat','pscore')
resultsLH = summarise_data(matched_df,'treat','re78',sumvars)

matched_df = nearest_neighbour(obs.sample(frac=1).reset_index(drop=True),'treat','pscore')
resultsR = summarise_data(matched_df,'treat','re78',sumvars)

# ---- Nearest Neighbour Matching with Replacement
def nearest_neighbour_replacement(df, treat_col, pscore_col):
    treated = df[df[treat_col] == 1].copy()
    control = df[df[treat_col] == 0].copy()

    matched_pairs = []
    for idx, treat_row in treated.iterrows():
        control['distance'] = (control[pscore_col] - treat_row[pscore_col]).abs()
        closest_control_idx = control['distance'].idxmin()
        closest_control_row = control.loc[closest_control_idx]
        matched_pairs.append((treat_row, closest_control_row))
        
    matched_df = pd.DataFrame(
      {
         'treated': [t[0] for t in matched_pairs],
         'control': [t[1] for t in matched_pairs]
      }
    )
    matched_treated = pd.DataFrame([t[0] for t in matched_pairs])
    matched_control = pd.DataFrame([t[1] for t in matched_pairs])
    matched_units_df = pd.concat([matched_treated, matched_control], ignore_index=True)
    return matched_units_df

matched_df = nearest_neighbour_replacement(obs,'treat','pscore')
resultsNNR = summarise_data(matched_df,'treat','re78',sumvars)
print(resultsNNR['difference_of_means'])
print(resultsNNR['number_controls'])
print(resultsNNR['average_values'])

# ---- Caliper Matching
def caliper_match(df, treat_col, pscore_col, caliper):
    treated = df[df[treat_col] == 1].copy()
    control = df[df[treat_col] == 0].copy()

    matched_pairs = []
    for idx, treat_row in treated.iterrows():

        control['distance'] = (control[pscore_col] - treat_row[pscore_col]).abs()
        control_in_caliper = control[control['distance'] <= caliper]


        if not control_in_caliper.empty:
            num_observations = control_in_caliper.shape[0]
            avg_control_row = control_in_caliper.mean(numeric_only=True)
            avg_control_row['NY0']=num_observations 
            matched_pairs.append((treat_row, avg_control_row))
        else:
            # If no matches are found within the caliper, find the closest match
            closest_match = control.loc[control['distance'].idxmin()].copy()            
            closest_match['NY0'] = 1
            matched_pairs.append((treat_row, closest_match))


    matched_treated = pd.DataFrame([t[0] for t in matched_pairs])
    matched_control = pd.DataFrame([t[1] for t in matched_pairs])
    
    matched_units_df = pd.concat([matched_treated, matched_control], ignore_index=True)
    return matched_units_df

calipers = [0.00001, 0.00005, 0.0001]
resultsCaliper = []

for caliper in calipers:
    matched_df_caliper = caliper_match(obs, 'treat', 'pscore', caliper)
    print(matched_df_caliper['NY0'].sum())
    resultsC1 = summarise_data(matched_df_caliper,'treat','re78',sumvars)
    resultsCaliper.append(resultsC1)
    print(resultsC1)

print(resultsCaliper)

# ---- Bringing things together
# Summarize unmatched difference in means and experimental estimate
resultsNC = summarise_data(obs, 'treat', 're78', sumvars)
resultsExp = summarise_data(exp, 'treat', 're78', sumvars)

# ---- Bringing things together
# Create the DataFrame with the specified row and column labels
row_labels = ["NSW", "CPS", "Low-to-High", "High-to-Low", "Random", 
              "Caliper 0.00001", "Caliper 0.00005", "Caliper 0.0001", "NN Replacement"]
col_labels = ["Age", "School", "Black", "Hispanic", "No Degree", "Married", "RE74", "RE75", "ATT"]

results_df = pd.DataFrame(index=row_labels, columns=col_labels)

# Mapping the results to the row labels
results_mapping = {
    "NSW": resultsExp,
    "CPS": resultsNC,
    "Low-to-High": resultsLH,
    "High-to-Low": resultsHL,
    "Random": resultsR,
    "Caliper 0.00001": resultsCaliper[0],
    "Caliper 0.00005": resultsCaliper[1],
    "Caliper 0.0001": resultsCaliper[2],
    "NN Replacement": resultsNNR
}

# Fill the DataFrame with the results
for label, result in results_mapping.items():
    results_df.loc[label] = [
        result['average_values']['age'], 
        result['average_values']['education'], 
        result['average_values']['black'], 
        result['average_values']['hispanic'], 
        result['average_values']['nodegree'], 
        result['average_values']['married'], 
        result['average_values']['re74'], 
        result['average_values']['re75'], 
        result['difference_of_means']
    ]

# Display the DataFrame
results_df

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.api as sm
from statsmodels.formula.api import ols
from scipy.stats import ttest_ind
from scipy.spatial import distance

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Read the dataset
birth_weight = pd.read_csv("data/Almond_et_al_2005.csv")
print(birth_weight.columns)

# Recode variables
birth_weight['mmarried'] = (birth_weight['mmarried'] == "Married").astype(int)
birth_weight['fbaby'] = (birth_weight['fbaby'] == "Yes").astype(int)
birth_weight['mbsmoke'] = (birth_weight['mbsmoke'] == "Smoker").astype(int)

# Define covariates
covariates = ['mmarried', 'mage', 'fage', 'mrace', 'frace',
              'medu', 'fbaby', 'monthslb', 'fhisp', 'foreign',
              'order', 'prenatal', 'deadkids', 'lbweight']
              

covariate_labels = {
    'mmarried': 'Married',
    'mage': "Mother's Age",
    'fage': "Father's Age",
    'mrace': "Mother's Race",
    'frace': "Father's Race",
    'medu': "Mother's Education",
    'fbaby': 'First Baby',
    'monthslb': 'Months Since Last Birth',
    'fhisp': 'Father Hispanic',
    'foreign': 'Mother Foreign Born',
    'order': 'Birth Order',
    'prenatal': 'Prenatal Care',
    'deadkids': 'Previous Child Death',
    'lbweight': 'Low Birth Weight'
}

covariates_full = [covariate_labels[cov] for cov in covariates]

# Apply the labels for pscore and treatment variables
pscore_label = 'Propensity Score'
treatment_label = 'Mother Smoked'
outcome_label = 'Birth Weight'

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Estimate Propensity Scores using logistic regression
X = sm.add_constant(birth_weight[covariates])
y = birth_weight['mbsmoke']
logit_model = sm.Logit(y, X).fit()
birth_weight['pscore'] = logit_model.predict(X)

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
#Sort values from lowest to highest
sorted_values = np.sort(birth_weight['pscore'])

# Calculate the cumulative density (0 for lowest up to 1 for highest)
cdf = np.arange(1, len(sorted_values) + 1) / len(sorted_values)

# Plot the cumulative density function
plt.plot(sorted_values, cdf, marker='.', linestyle='none')
plt.xlabel(r'$\widehat{Smokes}$')
plt.ylabel('Cumulative Density')
plt.grid(True)
plt.show()

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
def nearest_neighbour(df, treat_col, pscore_col):
    """
    This function returns a matched control for each unit with treat_col==1.  
    To generate this matched control, it finds the closest unit with 
    treat_col==0 based on the variable indicated in pscore_col.  Once units
    are used as a matched control, they are removed from potential future
    controls (matching without replacement).
    """
    # Separate treatment and control groups
    treated = df[df[treat_col] == 1].copy()
    control = df[df[treat_col] == 0].copy()

    # Index for holding controls which have been previously used in match
    matched_pairs = []

    # Iterate through each treated unit and find matched control
    for idx, treat_row in treated.iterrows():
        # Compute the absolute differences between the treated unit and all control units
        control['distance'] = (control[pscore_col] - treat_row[pscore_col]).abs()
        
        # Find the control unit with the minimum distance
        closest_control_idx = control['distance'].idxmin()
        closest_control_row = control.loc[closest_control_idx]

        # Append the treated and control units as a matched pair
        matched_pairs.append((treat_row, closest_control_row))
        
        # Remove the matched control unit from the control group
        control = control.drop(closest_control_idx)

    # Combine the matched pairs back into a single DataFrame
    matched_treated = pd.DataFrame([t[0] for t in matched_pairs])
    matched_control = pd.DataFrame([t[1] for t in matched_pairs])

    matched_units_df = pd.concat([matched_treated, matched_control], ignore_index=True)
    return matched_units_df

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
matched_data = nearest_neighbour(birth_weight, 'mbsmoke', 'pscore')

N_orig   = birth_weight['mbsmoke'].value_counts() 
print(N_orig)
N_match  = matched_data['mbsmoke'].value_counts()
print(N_match)

# ---- Trimming to Ensure Common Support
# Visualization of Propensity Score overlap
plt.figure(figsize=(10, 6))
for label, df in birth_weight.groupby('mbsmoke'):
    # Use the treatment label for clarity in the legend
    smoker_label = 'Yes' if label == 1 else 'No'
    plt.hist(df['pscore'], bins=50, alpha=0.5, label=f'{treatment_label}: {smoker_label}', density=True)

# Apply the labels for the axes and title
plt.xlabel(pscore_label)
plt.ylabel('Density')
plt.title(f'{pscore_label} Overlap')
plt.legend(title=treatment_label)
plt.show()

# ---- Trimming to Ensure Common Support
# Separate treated and control groups based on the defined labels
treated = birth_weight[birth_weight['mbsmoke'] == 1]
control = birth_weight[birth_weight['mbsmoke'] == 0]

# Check for overlap and update the output to be more descriptive
overlap_check = birth_weight.groupby('mbsmoke')['pscore'].agg(['min', 'max'])
overlap_check.index = [f'{treatment_label}: Yes', f'{treatment_label}: No']  # Use labels instead of 1 and 0

print("Overlap Check for Propensity Scores:")
print(overlap_check)

# ---- Minima and Maxima Comparison
# Define function to implement minima and maxima comparison
def minima_maxima_trimming(df, treat_col, pscore_col):
    treated = df[df[treat_col] == 1]
    control = df[df[treat_col] == 0]

    min_treated_pscore = treated[pscore_col].min()
    max_treated_pscore = treated[pscore_col].max()
    min_control_pscore = control[pscore_col].min()
    max_control_pscore = control[pscore_col].max()

    common_support_min = max(min_treated_pscore, min_control_pscore)
    common_support_max = min(max_treated_pscore, max_control_pscore)

    trimmed_df = df[(df[pscore_col] >= common_support_min) & (df[pscore_col] <= common_support_max)]
    return trimmed_df

# ---- Minima and Maxima Comparison
# Visualization of Propensity Score overlap after trimming
trimmed_birth_weight = minima_maxima_trimming(birth_weight, 'mbsmoke', 'pscore')
plt.figure(figsize=(10, 6))
for label, df in trimmed_birth_weight.groupby('mbsmoke'):
    # Use the treatment label for clarity in the legend
    smoker_label = 'Yes' if label == 1 else 'No'
    plt.hist(df['pscore'], bins=50, alpha=0.5, label=f'{treatment_label}: {smoker_label}', density=True)


plt.xlabel(pscore_label)
plt.ylabel('Density')
plt.title(f'{pscore_label} Overlap after Trimming')
plt.legend(title=treatment_label)
plt.show()

# ---- Trimming based on the support region
from scipy.stats import gaussian_kde

# Plot kernel density estimates
sns.kdeplot(treated['pscore'], label='Treated')
sns.kdeplot(control['pscore'], label='Control')

# ---- Trimming based on the support region
df            = birth_weight 
treatment_col = 'mbsmoke'
pscore_col    = 'pscore'
# Separate treated (D=1) and control (D=0) groups
treated = df[df[treatment_col] == 1].copy()
control = df[df[treatment_col] == 0].copy()

# Estimate the density functions for treated and control groups
# Nonparametric density estimators (KDE) for each group
kde_treated = gaussian_kde(treated[pscore_col])
kde_control = gaussian_kde(control[pscore_col])

# Apply densities to all units to consider density of P|D=1 and P|D=0 
df['density1'] = kde_treated(df[pscore_col])
df['density0'] = kde_control(df[pscore_col])

# ---- Trimming based on the support region
# Count observations for which density1 > 0.05 and density2 > 0.05
cq = 0.05
nkeep = len(df[(df['density1'] > cq) & (df['density0'] > cq)])
pkeep = nkeep/len(df) 

print(f"Setting density at {cq} results in {pkeep*100}% of data kept")

# ---- Trimming based on the support region
cq = 0.25
nkeep = len(df[(df['density1'] > cq) & (df['density0'] > cq)])
pkeep = nkeep/len(df) 

print(f"Setting density at {cq} results in {pkeep*100}% of data kept")

# ---- Trimming based on the support region
pkeep = 1
cq    = 0
delta = 0.0001
while pkeep>0.98:
    cq = cq+delta
    nkeep = len(df[(df['density1'] > cq) & (df['density0'] > cq)])
    pkeep = nkeep/len(df) 

print(f"The trim value is {cq}, resulting in a final dataset of {nkeep} ({pkeep*100}% of data).")

trimmed_data = df[(df['density1'] > cq) & (df['density0'] > cq)]

# ---- Trimming based on the support region
# Visualize the overlap after trimming
plt.figure(figsize=(10, 6))
for label, df_group in trimmed_data.groupby('mbsmoke'):
    plt.hist(df_group['pscore'], bins=30, alpha=0.5, label=f'Mother Smoked: {label}', density=True)
plt.xlabel('Propensity Score')
plt.ylabel('Density')
plt.title('Propensity Score Overlap after Ensuring Common Support')
plt.legend(title='Mother Smoked')
plt.show()

# ---- t-Tests of Balance
def balance_table_ttest(data, columns, group, alpha=0.05):
    """
    This function calculates the balance of covariates between groups using t-tests,
    and indicates whether the null hypothesis of equal means is rejected at the specified significance level.
    """
    balance_results = {}
    for col in columns:
        group1 = data[data[group] == 1][col]
        group0 = data[data[group] == 0][col]
        t_stat, p_val = ttest_ind(group1, group0, equal_var=False)  # Only two values are returned
        reject_null = p_val < alpha
        balance_results[covariate_labels[col]] = {  
            't-statistic': t_stat,
            'p-value': p_val,
            'Reject Null (p < {:.2f})'.format(alpha): reject_null
        }
    return pd.DataFrame(balance_results).T

# ---- t-Tests of Balance
# Define the significance level
alpha = 0.05

# Check balance before matching
print("Balance before matching (t-test)")
balance_before = balance_table_ttest(birth_weight, covariates, 'mbsmoke', alpha)
balance_before

# ---- t-Tests of Balance
# Check balance after matching
print("Balance after matching (t-test)")
balance_after = balance_table_ttest(matched_data, covariates, 'mbsmoke', alpha)
balance_after

# ---- Standardized mean differences
# Function to calculate standardized mean differences
def standardized_mean_differences(df, treatment, covariates):
    treated = df[df[treatment] == 1]
    control = df[df[treatment] == 0]
    
    smd = {}
    for covariate in covariates:
        mean_treated = treated[covariate].mean()
        mean_control = control[covariate].mean()
        pooled_std = np.sqrt((treated[covariate].var() + control[covariate].var()) / 2)
        smd[covariate] = (mean_treated - mean_control) / pooled_std
    
    return smd

# ---- Standardized mean differences
# Calculate standardized mean differences before and after matching
smd_unadjusted = standardized_mean_differences(birth_weight, 'mbsmoke', covariates)
smd_adjusted = standardized_mean_differences(matched_data, 'mbsmoke', covariates)

# Create a DataFrame for the results
smd_df = pd.DataFrame({
    'Covariate': covariates_full,  # Use full names insted of varlabels
    'Unadjusted': [smd_unadjusted[cov] for cov in covariates],
    'Adjusted': [smd_adjusted[cov] for cov in covariates]
})
smd_df

# ---- Standardized mean differences
# Melt the DataFrame for easier plotting
smd_melted = smd_df.melt(id_vars='Covariate', var_name='Sample', value_name='Mean Differences')

# Plot with labeled covariates
plt.figure(figsize=(10, 6))
for sample in smd_melted['Sample'].unique():
    subset = smd_melted[smd_melted['Sample'] == sample]
    plt.scatter(subset['Mean Differences'], subset['Covariate'], label=sample, s=100)
plt.axvline(x=0, color='grey', linestyle='--')
plt.xlabel('Standardized Mean Differences')
plt.ylabel('Covariate')
plt.title('Covariate Balance Before and After Matching')
plt.legend(title='Sample')
plt.show()

# ---- Comparing Covariate Balance Before and After Trimming
# Generate match based on trimmed data
matched_trimmed_data = nearest_neighbour(trimmed_data, 'mbsmoke', 'pscore')

# Calculate standardized mean differences before and after trimming and matching
smd_unadjusted_trimmed = standardized_mean_differences(trimmed_data, 'mbsmoke', covariates)
smd_adjusted_trimmed = standardized_mean_differences(matched_trimmed_data, 'mbsmoke', covariates)

# Create a DataFrame for the results
smd_df_trimmed = pd.DataFrame({
    'Covariate': covariates_full,  # full names of variables
    'Unadjusted': [smd_unadjusted_trimmed[cov] for cov in covariates],
    'Adjusted': [smd_adjusted_trimmed[cov] for cov in covariates]
})
smd_df_trimmed

# ---- Comparing Covariate Balance Before and After Trimming
# Melt the DataFrame for easier plotting
smd_melted_trimmed = smd_df_trimmed.melt(id_vars='Covariate', var_name='Sample', value_name='Mean Differences')

# Plot with labeled covariates after trimming and matching
plt.figure(figsize=(10, 6))
for sample in smd_melted_trimmed['Sample'].unique():
    subset = smd_melted_trimmed[smd_melted_trimmed['Sample'] == sample]
    plt.scatter(subset['Mean Differences'], subset['Covariate'], label=sample, s=100)
plt.axvline(x=0, color='grey', linestyle='--')
plt.xlabel('Standardized Mean Differences')
plt.ylabel('Covariate')
plt.title('Covariate Balance after Trimming and Matching')
plt.legend(title='Sample')
plt.show()

# ---- Code Call-out 3.3 - Inverse Propensity Score Weighting, Regression and Matching
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.api as sm

# Load the data
df = pd.read_csv("data/Millimet_Tchernis_2009.csv")

# Rescale GDP to be in 1000s of dollars
df['rgdpch'] = df['rgdpch']/1000

# Create the necessary variables
df['rgdpchXareap']  = df['rgdpch'] * df['areap']
df['rgdpchXpolity'] = df['rgdpch'] * df['polity']
df['areapXpolity']  = df['areap']  * df['polity']

# Define covariates and treatment variable
covariates = ['rgdpch', 'polity', 'areap',
              'rgdpchXareap', 'rgdpchXpolity', 'areapXpolity']
treatment  = 'gattwto'
outcome    = 'co2perc'

# ---- Matching-based estimation
from statsmodels.discrete.discrete_model import Logit
import seaborn as sns

X = df[covariates]
X = sm.add_constant(X)
y = df[treatment]

logit_model = Logit(y, X).fit()
df['pscore'] = logit_model.predict(X)

df = df[(df['pscore'] >= 0.05) & (df['pscore'] <= 0.95)]

# ---- Matching-based estimation
matched_df_ATT = nearest_neighbour_replacement(df, treatment, 'pscore')
ATT_match = matched_df_ATT[matched_df_ATT[treatment] == 1][outcome].mean() - matched_df_ATT[matched_df_ATT[treatment] == 0][outcome].mean()
ATT_match

# ---- Matching-based estimation
df['untreat'] = 1 - df[treatment]
matched_df_ATU = nearest_neighbour_replacement(df, 'untreat', 'pscore')
matched_df_ATE = pd.concat([matched_df_ATT, matched_df_ATU], axis=0)

ATE_match = matched_df_ATE[matched_df_ATE[treatment] == 1][outcome].mean() - matched_df_ATE[matched_df_ATE[treatment] == 0][outcome].mean()
ATE_match

# ---- Regression-based estimation
# Re-scale all variables so that they are mean-zero
for column in covariates:
    df[column] = (df[column] - df[column].mean())

interaction_terms = [f'{var}_T' for var in covariates]
df[interaction_terms] = df[covariates].multiply(df[treatment], axis=0)
df.head()

# ---- Regression-based estimation
# Prepare the data for regression
X = df[covariates + interaction_terms + [treatment]]
X = sm.add_constant(X)
y = df[outcome]


# Perform the linear regression
reg_model = sm.OLS(y, X).fit()
print(reg_model.summary())

# Extract the coefficient for the treatment variable (ATT)
coef_treatment = reg_model.params[treatment]

# ---- Regression-based estimation
# Prepare the data for regression
df_control = df[df[treatment] == 0]
X_control = df_control[covariates]
X_control = sm.add_constant(X_control)
y_control = df_control[outcome]

model = sm.OLS(y_control, X_control).fit()
print(model.summary())

X_full = df[covariates]
X_full = sm.add_constant(X_full)
df['Y0hat'] = model.predict(X_full)

# ---- Regression-based estimation
df_treat = df[df[treatment] == 1]
X_treat = df_treat[covariates]
X_treat = sm.add_constant(X_treat)
y_treat = df_treat[outcome]

model = sm.OLS(y_treat, X_treat).fit()
print(model.summary())
df['Y1hat'] = model.predict(X_full)

# ---- Regression-based estimation
df['tau_i'] = df['Y1hat']-df['Y0hat']
print(df['tau_i'].mean())

# ---- Regression-based estimation
df['tau_ii'] = df[treatment] *(df[outcome]-df['Y0hat']) + (1-df[treatment])*(df['Y1hat']-df[outcome])
print(df['tau_ii'].mean())

# ---- Regression-based estimation
att_reg = df['tau_i'][df[treatment]==1].mean()
print(f"ATT from Regression: {att_reg}")

# ---- Inverse Propensity Score Weighting
df['weights'] = np.where(df[treatment] == 1, 1 / df['pscore'], 1 / (1 - df['pscore']))

sns.set_palette("Set1", 2)
hue_order = [1, 0]
sns.scatterplot(x="pscore", y=outcome, data=df, size="weights", hue="gattwto", alpha=0.3, hue_order=hue_order)

# ---- Inverse Propensity Score Weighting
sns.scatterplot(x="pscore", y=outcome, data=df[df['gattwto'] == 1], size="weights", alpha=0.6)
sns.scatterplot(x="pscore", y=outcome, data=df[df['gattwto'] == 0], size="weights", alpha=0.5)

# ---- Inverse Propensity Score Weighting
y = df[outcome]
df['Y_w'] = np.where(df[treatment] == 1, y / df['pscore'], y / (1 - df['pscore']))
df['W_w'] = np.where(df[treatment] == 1, 1 / df['pscore'], 1 / (1 - df['pscore']))

NT = df['Y_w'][df[treatment]==1].sum()
NC = df['Y_w'][df[treatment]==0].sum()
DT = df['W_w'][df[treatment]==1].sum()
DC = df['W_w'][df[treatment]==0].sum()

ATE = (NT/DT)-(NC/DC)
print(f"The ATE is: {ATE}")

# ---- Inverse Propensity Score Weighting
y = df[outcome]

X = df[[treatment]]
X = sm.add_constant(X)

# Perform the linear regression
reg_model = sm.WLS(y, X, weights=df['weights']).fit()
print(reg_model.summary())

# ---- Inverse Propensity Score Weighting
Y1_df = df[df[treatment]==1]
Y0_df = df[df[treatment]==0]

Y1_mean = np.average(Y1_df[outcome], weights=Y1_df['weights'])
Y0_mean = np.average(Y0_df[outcome], weights=Y0_df['weights'])

print(f"Control group average is {Y0_mean:.4f}.  Treatment group average is {Y1_mean:.4f}. ATE is {Y1_mean-Y0_mean:.4f}.")

# ---- Inverse Propensity Score Weighting
df['weightsATT'] = np.where(df[treatment] == 1, 1,   df['pscore'] / (1 - df['pscore']))
df['Y_w']        = np.where(df[treatment] == 1, y, y*df['pscore'] / (1 - df['pscore']))

NT = df['Y_w'][df[treatment]==1].sum()
NC = df['Y_w'][df[treatment]==0].sum()
DT = df['weightsATT'][df[treatment]==1].sum()
DC = df['weightsATT'][df[treatment]==0].sum()

ATT = (NT/DT)-(NC/DC)
print(f"The ATT is: {ATT:.5f}")

# ---- Inverse Propensity Score Weighting
reg_model = sm.WLS(y, X, weights=df['weightsATT']).fit()
print(reg_model.summary())
