# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import pandas as pd
data = pd.read_csv("data/Porter_Serra_2020.csv", sep = ";")

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
from regpyhdfe import Regpyhdfe

data['Constant'] = 1
LPM = Regpyhdfe(df = data[data['female'] == 1], target = 'econmajor', 
                predictors = ['yr_2016', 'treatment_class', 'treat2016',
                              'female_prof', 'instate', 'freshman',
                              'american', 'ACumGPA', 'gradePrinciples',
                              'small_class', 'Constant'],
                cluster_ids=['class_fe2']).fit()
print(LPM.summary2())

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
beta3_hat    = LPM.params['treat2016']
se_beta3_hat = LPM.bse['treat2016']
t_beta3_hat  = LPM.tvalues['treat2016']
eps_hat      = LPM.resid

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
LPM_r = Regpyhdfe(df = data[data['female'] == 1], target = 'econmajor',
                  predictors = ['yr_2016', 'treatment_class', 'female_prof', 
                                'instate', 'freshman', 'american', 'ACumGPA', 
                                'gradePrinciples', 'small_class', 'Constant'],
                  cluster_ids=['class_fe2']).fit()
eps_tilde = LPM_r.resid

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
B = 999
WildClusterBootstrap = pd.DataFrame({'beta3': [float('nan')] * B,
                                     'se_beta3': [float('nan')] * B,
                                     't_stat': [float('nan')] * B})
bsample = data[data['female'] == 1][['econmajor', 'yr_2016', 'treatment_class', 
                                     'treat2016', 'female_prof', 'instate', 
                                     'freshman', 'american', 'ACumGPA', 
                                     'gradePrinciples', 'small_class', 
                                     'class_fe2', 'Constant']].reset_index(drop = False)
bsample['eps_tilde'] = eps_tilde

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import random
clusters = pd.DataFrame({'class_fe2': bsample['class_fe2'].unique(),
                         'ag': random.choices([-1, 1], k = 12)})
print(clusters)
bsample = pd.merge(left = bsample, right = clusters, how = 'left',
                   on = 'class_fe2')

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
bsample['berrors'] = bsample['eps_tilde'] * bsample['ag']

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
bsample['beconmajor'] = (LPM_r.params['Constant'] + 
                         LPM_r.params['yr_2016'] * bsample['yr_2016'] +
                         LPM_r.params['treatment_class'] * bsample['treatment_class'] +
                         LPM_r.params['female_prof'] * bsample['female_prof'] +
                         LPM_r.params['instate'] * bsample['instate'] +
                         LPM_r.params['freshman'] * bsample['freshman'] +
                         LPM_r.params['american'] * bsample['american'] +
                         LPM_r.params['ACumGPA'] * bsample['ACumGPA'] +
                         LPM_r.params['gradePrinciples'] * bsample['gradePrinciples'] +
                         LPM_r.params['small_class'] * bsample['small_class'] +
                         bsample['berrors'])

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
LPM_b = Regpyhdfe(df = bsample, target = 'beconmajor',
                  predictors = ['yr_2016', 'treatment_class', 'female_prof', 
                                'instate', 'freshman', 'american', 'ACumGPA', 
                                'gradePrinciples', 'small_class', 'Constant',
                                'treat2016'],
                  cluster_ids = ['class_fe2']).fit()
print(LPM_b.summary2())

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
WildClusterBootstrap.loc[0,'beta3']    = LPM_b.params['treat2016']
WildClusterBootstrap.loc[0,'se_beta3'] = LPM_b.bse['treat2016']
WildClusterBootstrap.loc[0,'t_stat']   = LPM_b.tvalues['treat2016']

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
for b in range(1,B):
  # Erase from common data frame the data of previous replication
  bsample = bsample.drop(columns = ['ag', 'berrors', 'beconmajor'])
  # Add new replication data
  clusters = pd.DataFrame({'class_fe2': bsample['class_fe2'].unique(),
                             'ag': random.choices([-1, 1], k = 12)})
  bsample = pd.merge(left = bsample, right = clusters, how = 'left',
                       on = 'class_fe2')
  bsample['berrors'] = bsample['eps_tilde'] * bsample['ag']
  bsample['beconmajor'] = (LPM_r.params['Constant'] + 
                             LPM_r.params['yr_2016'] * bsample['yr_2016'] +
                             LPM_r.params['treatment_class'] * bsample['treatment_class'] +
                             LPM_r.params['female_prof'] * bsample['female_prof'] +
                             LPM_r.params['instate'] * bsample['instate'] +
                             LPM_r.params['freshman'] * bsample['freshman'] +
                             LPM_r.params['american'] * bsample['american'] +
                             LPM_r.params['ACumGPA'] * bsample['ACumGPA'] +
                             LPM_r.params['gradePrinciples'] * bsample['gradePrinciples'] +
                             LPM_r.params['small_class'] * bsample['small_class'] +
                             bsample['berrors'])
  # Estimate artificial model
  LPM_b = Regpyhdfe(df = bsample, target = 'beconmajor',
                      predictors = ['yr_2016', 'treatment_class', 'female_prof', 
                                    'instate', 'freshman', 'american', 'ACumGPA', 
                                    'gradePrinciples', 'small_class', 'Constant',
                                    'treat2016'],
                      cluster_ids = ['class_fe2']).fit()
  # Store values
  WildClusterBootstrap.loc[b,'beta3']    = LPM_b.params['treat2016']
  WildClusterBootstrap.loc[b,'se_beta3'] = LPM_b.bse['treat2016']
  WildClusterBootstrap.loc[b,'t_stat']   = LPM_b.tvalues['treat2016']

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import seaborn as sns
sns.set_style('dark') 
WildClusterBootstrap.plot(kind = 'hist', column = 't_stat', bins = 20,
                          title = '', legend = '', ylabel = '',
                          xlabel = 'Bootstrap t-statistics')

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
pval = (abs(WildClusterBootstrap['t_stat']) > abs(t_beta3_hat)).mean()
print('The p-value is: ', round(pval, 3))

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import statsmodels.formula.api as sm
from wildboottest.wildboottest import wildboottest

model = sm.ols(data = data[data['female'] == 1].reset_index(), 
               formula = 'econmajor ~ yr_2016 + treatment_class + treat2016' +
               ' + female_prof + instate + freshman + american + ACumGPA +' +
               ' gradePrinciples + small_class')

boot = wildboottest(model, param = 'treat2016', B = 999,
                     cluster = data[data['female'] == 1].reset_index().class_fe2)
print('The p-value with the user-written function is: ' +
      str(round(boot['p-value'].iloc[0], 3)))

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import numpy as np

ClusterBootstrap = []
for _ in range(999):
    sampled_clusters = random.choices(clusters.class_fe2, k = 12)
    bootstrap_sample = pd.concat([data[(data['class_fe2'] == cluster) & (data['female'] == 1)] for cluster in sampled_clusters])
    model = sm.ols(data = bootstrap_sample, 
                   formula = 'econmajor ~ yr_2016 + treatment_class + treat2016' +
                   ' + female_prof + instate + freshman + american + ACumGPA +' +
                   ' gradePrinciples + small_class').fit()
    ClusterBootstrap.append(model.params['treat2016'])
np.percentile(a = ClusterBootstrap, q = [2.5, 97.5])

# ---- Code Call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decomposition
import pandas as pd
import numpy as np

Data = pd.DataFrame({'unit': np.ceil(np.arange(1,31)/10), 
                     'year': np.tile(np.arange(2000, 2010), 3)})
Data.head()

# ---- Code Call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decomposition
Data['treat'] = np.where(Data['unit'] == 2, 2006, 
                         np.where(Data['unit'] == 3, 2003, 0))
Data['time'] = np.where(Data['treat'] == 0, 0, Data['year'] - Data['treat'])
Data['post'] = np.where(((Data['time'] >= 0) & (Data['treat'] != 0)), 1, 0)

# ---- Code Call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decomposition
Data['y1'] = 2 + (Data['year'] - 2000) * 0.2 + 1 * Data['unit'] + 1 * Data['post'] * Data['unit'] + 0 * Data['post'] * Data['unit'] * (Data['time'])

# ---- Code Call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decomposition
Data['y2'] = 2 + (Data['year'] - 2000) * 0.2 + 1 * Data['unit'] + 1 * Data['post'] * Data['unit'] + 0.45 * Data['post'] * Data['unit'] * (Data['time'])

# ---- Code Call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decomposition
import seaborn as sns
import matplotlib.pyplot as plt
sns.set_theme()
[Fig1, ax] = plt.subplots(1,2)
PanelA = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', size=1, ax = ax[0]) 
PanelA = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', marker="$\circ$", ax = ax[0])
PanelA = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', size=1, ax = ax[0])
PanelA = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', ax = ax[0])
PanelA = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', size=1, ax = ax[0])
PanelA = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', marker='s', ax = ax[0])
PanelA.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelA.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelA.set_yticks([0, 2, 4, 6, 8, 10, 12])
PanelA.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelA.legend([],[], frameon=False)
PanelA.set_ylabel('Outcome Variable')
PanelA.set_xlabel('Time')
PanelA.set_title('(a) Simple Decomposition')
PanelB = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', size=1, ax = ax[1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', marker="$\circ$", ax = ax[1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', size=1, ax = ax[1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', ax = ax[1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', size=1, ax = ax[1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', marker='s', ax = ax[1])
PanelB.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelB.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelB.set_yticks([0, 5, 10, 15, 20])
PanelB.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelB.legend([],[], frameon=False)
PanelB.set_ylabel('Outcome Variable')
PanelB.set_xlabel('Time')
PanelB.set_title('(b) Decomposition with trends')

# ---- The Two-way Fixed Effect Estimator
import statsmodels.api as sm

case1 = sm.OLS.from_formula('y1 ~ post + C(unit) + C(year)', data=Data).fit()
print("The parameter estimated by two-way fixed effects regression for case 1 is: ", case1.params["post"])
case2 = sm.OLS.from_formula('y2 ~ post + C(unit) + C(year)', data=Data).fit()
print("The parameter estimated by two-way fixed effects regression for case 2 is: ", case2.params["post"])

# ---- (a) Simple Decomposition
# Generate axis with some space for labels
[Fig2, ax] = plt.subplots(2,2)
Fig2.subplots_adjust(hspace=0.45)
### PanelA
PanelA = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,0]) 
PanelA = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', marker="$\circ$", ax = ax[0,0])
PanelA = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,0], alpha = 0.1)
PanelA = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', ax = ax[0,0], alpha = 0.1)
PanelA = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,0])
PanelA = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', marker='s', ax = ax[0,0])
PanelA.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelA.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelA.set_yticks([0, 2, 4, 6, 8, 10, 12])
PanelA.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelA.legend([],[], frameon=False)
PanelA.set_ylabel('Outcome Variable')
PanelA.set_xlabel('Time')
PanelA.set_title('A. Early Group v/s Untreated Group')
### PanelB
PanelB = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y1',
                      color='black', marker="$\circ$", ax = ax[0,1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y1',
                      color='black', ax = ax[0,1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', size=1, ax = ax[0,1], alpha = 0.1)
PanelB = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y1',
                      color='black', marker='s', ax = ax[0,1], alpha = 0.1)
PanelB.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelB.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelB.set_yticks([0, 2, 4, 6, 8, 10, 12])
PanelB.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelB.legend([],[], frameon=False)
PanelB.set_ylabel('Outcome Variable')
PanelB.set_xlabel('Time')
PanelB.set_title('B. Later Group v/s Untreated Group')
### PanelC
PanelC = sns.lineplot(data=Data[(Data['unit'] == 1) & (Data['year'] < 2006)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,0], 
                      alpha = 0.1) 
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 1) & (Data['year'] < 2006)], 
                         x ='year', y='y1', color='black', marker="$\circ$", 
                         ax = ax[1,0], alpha = 0.1)
PanelC = sns.lineplot(data=Data[(Data['unit'] == 2) & (Data['year'] < 2006)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,0])
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 2) & (Data['year'] < 2006)], 
                         x ='year', y='y1', color='black', ax = ax[1,0])
PanelC = sns.lineplot(data=Data[(Data['unit'] == 3) & (Data['year'] < 2006)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,0])
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 3) & (Data['year'] < 2006)], 
                         x ='year', y='y1', color='black', marker='s', 
                         ax = ax[1,0])
PanelC.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelC.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelC.set_yticks([0, 2, 4, 6, 8, 10, 12])
PanelC.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelC.legend([],[], frameon=False)
PanelC.set_ylabel('Outcome Variable')
PanelC.set_xlabel('Time')
PanelC.set_title('C. Early Group v/s Later Group Before 2006')
### PanelD
PanelD = sns.lineplot(data=Data[(Data['unit'] == 1) & (Data['year'] > 2002)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,1], 
                      alpha = 0.1)
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 1) & (Data['year'] > 2002)], 
                         x ='year', y='y1', color='black', marker="$\circ$", 
                         ax = ax[1,1], alpha = 0.1)
PanelD = sns.lineplot(data=Data[(Data['unit'] == 2) & (Data['year'] > 2002)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,1])
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 2) & (Data['year'] > 2002)], 
                         x ='year', y='y1', color='black', ax = ax[1,1])
PanelD = sns.lineplot(data=Data[(Data['unit'] == 3) & (Data['year'] > 2002)], 
                      x ='year', y='y1', color='black', size=1, ax = ax[1,1])
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 3) & (Data['year'] > 2002)], 
                         x ='year', y='y1', color='black', marker='s', 
                         ax = ax[1,1])
PanelD.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelD.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelD.set_yticks([0, 2, 4, 6, 8, 10, 12])
PanelD.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelD.legend([],[], frameon=False)
PanelD.set_ylabel('Outcome Variable')
PanelD.set_xlabel('Time')
PanelD.set_title('D. Early Group v/s Later Group After 2003')

# ---- A. Early Group v/s Untreated Group
((Data[(Data['unit'] == 3) & (Data['post'] == 1)]['y1'].mean() - 
 Data[(Data['unit'] == 3) & (Data['post'] == 0)]['y1'].mean()) -
(Data[(Data['unit'] == 1) & (Data['year'] >= 2003)]['y1'].mean() - 
 Data[(Data['unit'] == 1) & (Data['year'] < 2003)]['y1'].mean()))

# ---- A. Early Group v/s Untreated Group
Data['post2003'] = np.where(Data['year'] >= 2003, 1, 0)
sm.OLS.from_formula('y1 ~ C(post2003) + C(unit) + C(post2003):C(unit)', 
                    data=Data[Data['unit'] != 2]).fit().summary()

# ---- A. Early Group v/s Untreated Group
sm.OLS.from_formula('y1 ~ post  + C(year) + C(unit)', 
                    data=Data[Data['unit'] != 2]).fit().summary()

# ---- A. Early Group v/s Untreated Group
bku = sm.OLS.from_formula('y1 ~ post  + C(year) + C(unit)', 
                    data=Data[Data['unit'] != 2]).fit().params['post']

# ---- B. Later Group v/s Untreated Group
blu = sm.OLS.from_formula('y1 ~ post  + C(year) + C(unit)', 
                    data=Data[Data['unit'] != 3]).fit().params['post']
print(blu)
print((Data[(Data['unit'] == 2) & (Data['post'] == 1)]['y1'].mean() - 
 Data[(Data['unit'] == 2) & (Data['post'] == 0)]['y1'].mean()) -
(Data[(Data['unit'] == 1) & (Data['year'] >= 2006)]['y1'].mean() - 
 Data[(Data['unit'] == 1) & (Data['year'] < 2006)]['y1'].mean()))
Data['post2006'] = np.where(Data['year'] >= 2006, 1, 0)
sm.OLS.from_formula('y1 ~ C(post2006) + C(unit) + C(post2006):C(unit)', 
                    data=Data[Data['unit'] != 3]).fit().summary()

# ---- C. Early Group v/s Later Group Before 2006
bklk = sm.OLS.from_formula('y1 ~ post  + C(year) + C(unit)', 
                    data=Data[(Data['unit'] != 1) & (Data['year'] < 2006)]).fit().params['post']
print(bklk)
print((Data[(Data['unit'] == 3) & ((Data['year'] >= 2003) & (Data['year'] < 2006))]['y1'].mean() - 
 Data[(Data['unit'] == 3) & (Data['year'] < 2003)]['y1'].mean()) -
(Data[(Data['unit'] == 2) & ((Data['year'] >= 2003) & (Data['year'] < 2006))]['y1'].mean() - 
 Data[(Data['unit'] == 2) & (Data['year'] < 2003)]['y1'].mean()))
sm.OLS.from_formula('y1 ~ C(post2003) + C(unit) + C(post2003):C(unit)', 
                    data=Data[(Data['unit'] != 1) & (Data['year'] < 2006)]).fit().summary()

# ---- D. Early Group v/s Later Group After 2003
bkll = sm.OLS.from_formula('y1 ~ post  + C(year) + C(unit)', 
                    data=Data[(Data['unit'] != 1) & (Data['year'] > 2002)]).fit().params['post']
print(bkll)
print((Data[(Data['unit'] == 2) & (Data['year'] > 2005)]['y1'].mean() - 
 Data[(Data['unit'] == 2) & ((Data['year'] >= 2003) & (Data['year'] < 2006))]['y1'].mean()) -
(Data[(Data['unit'] == 3) & (Data['year'] > 2005)]['y1'].mean() - 
 Data[(Data['unit'] == 3) & ((Data['year'] >= 2003) & (Data['year'] < 2006))]['y1'].mean()))
sm.OLS.from_formula('y1 ~ C(post2006) + C(unit) + C(post2006):C(unit)', 
                    data=Data[(Data['unit'] != 1) & (Data['year'] > 2002)]).fit().summary()

# ---- Weights
nk = 1/3
nl = 1/3
nu = 1/3

# ---- Weights
Dk = Data[Data['unit'] == 3]['post'].mean()
Dl = Data[Data['unit'] == 2]['post'].mean()

# ---- Weights
VkU = 0.5*0.5*(Dk)*(1-Dk)
VlU = 0.5*0.5*(Dl)*(1-Dl) 
Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
VD   = (sm.OLS.from_formula('post ~ C(unit) + C(year)', 
                           data=Data).fit().resid**2).mean()

# ---- Weights
wkU = (((nk + nu)**2)*VkU)/VD
print(wkU)
wlU = (((nl + nu)**2)*VlU)/VD
print(wlU)
wklk = ((((nk + nl)*(1-Dl))**2)*Vklk)/VD
print(wklk)
wkll = ((((nk + nl)*Dk)**2)*Vkll)/VD
print(wkll)

# ---- Weights
tau = wkU * bku + wlU * blu + wklk * bklk + wkll * bkll
print(tau)

# ---- (b) Decomposition with trends
# Generate axis with some space for labels
[Fig3, ax] = plt.subplots(2,2)
Fig3.subplots_adjust(hspace=0.45)
### PanelA
PanelA = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,0]) 
PanelA = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', marker="$\circ$", ax = ax[0,0])
PanelA = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,0], alpha = 0.1)
PanelA = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', ax = ax[0,0], alpha = 0.1)
PanelA = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,0])
PanelA = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', marker='s', ax = ax[0,0])
PanelA.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelA.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelA.set_yticks([0, 5, 10, 15, 20])
PanelA.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelA.legend([],[], frameon=False)
PanelA.set_ylabel('Outcome Variable')
PanelA.set_xlabel('Time')
PanelA.set_title('A. Early Group v/s Untreated Group')
### PanelB
PanelB = sns.lineplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 1], x ='year', y='y2',
                      color='black', marker="$\circ$", ax = ax[0,1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,1])
PanelB = sns.scatterplot(data=Data[Data['unit'] == 2], x ='year', y='y2',
                      color='black', ax = ax[0,1])
PanelB = sns.lineplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', size=1, ax = ax[0,1], alpha = 0.1)
PanelB = sns.scatterplot(data=Data[Data['unit'] == 3], x ='year', y='y2',
                      color='black', marker='s', ax = ax[0,1], alpha = 0.1)
PanelB.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelB.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelB.set_yticks([0, 5, 10, 15, 20])
PanelB.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelB.legend([],[], frameon=False)
PanelB.set_ylabel('Outcome Variable')
PanelB.set_xlabel('Time')
PanelB.set_title('B. Later Group v/s Untreated Group')
### PanelC
PanelC = sns.lineplot(data=Data[(Data['unit'] == 1) & (Data['year'] < 2006)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,0], 
                      alpha = 0.1) 
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 1) & (Data['year'] < 2006)], 
                         x ='year', y='y2', color='black', marker="$\circ$", 
                         ax = ax[1,0], alpha = 0.1)
PanelC = sns.lineplot(data=Data[(Data['unit'] == 2) & (Data['year'] < 2006)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,0])
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 2) & (Data['year'] < 2006)], 
                         x ='year', y='y2', color='black', ax = ax[1,0])
PanelC = sns.lineplot(data=Data[(Data['unit'] == 3) & (Data['year'] < 2006)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,0])
PanelC = sns.scatterplot(data=Data[(Data['unit'] == 3) & (Data['year'] < 2006)], 
                         x ='year', y='y2', color='black', marker='s', 
                         ax = ax[1,0])
PanelC.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelC.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelC.set_yticks([0, 5, 10, 15, 20])
PanelC.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelC.legend([],[], frameon=False)
PanelC.set_ylabel('Outcome Variable')
PanelC.set_xlabel('Time')
PanelC.set_title('C. Early Group v/s Later Group Before 2006')
### PanelD
PanelD = sns.lineplot(data=Data[(Data['unit'] == 1) & (Data['year'] > 2002)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,1], 
                      alpha = 0.1)
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 1) & (Data['year'] > 2002)], 
                         x ='year', y='y2', color='black', marker="$\circ$", 
                         ax = ax[1,1], alpha = 0.1)
PanelD = sns.lineplot(data=Data[(Data['unit'] == 2) & (Data['year'] > 2002)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,1])
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 2) & (Data['year'] > 2002)], 
                         x ='year', y='y2', color='black', ax = ax[1,1])
PanelD = sns.lineplot(data=Data[(Data['unit'] == 3) & (Data['year'] > 2002)], 
                      x ='year', y='y2', color='black', size=1, ax = ax[1,1])
PanelD = sns.scatterplot(data=Data[(Data['unit'] == 3) & (Data['year'] > 2002)], 
                         x ='year', y='y2', color='black', marker='s', 
                         ax = ax[1,1])
PanelD.axvline(2002, color = 'red', linestyle='dashed', linewidth=1)
PanelD.axvline(2005, color = 'red', linestyle='dashed', linewidth=1)
PanelD.set_yticks([0, 5, 10, 15, 20])
PanelD.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelD.legend([],[], frameon=False)
PanelD.set_ylabel('Outcome Variable')
PanelD.set_xlabel('Time')
PanelD.set_title('D. Early Group v/s Later Group After 2003')

# ---- (b) Decomposition with trends
# 2X2 DD Regressions
panelA = sm.OLS.from_formula('y2 ~ post + C(year) + C(unit)', 
                         data=Data[Data['unit'] != 2]).fit()
panelB = sm.OLS.from_formula('y2 ~ post + C(year) + C(unit)', 
                         data=Data[Data['unit'] != 3]).fit()
panelC = sm.OLS.from_formula('y2 ~ post + C(year) + C(unit)', 
                         data=Data[(Data['unit'] != 1) & (Data['year'] < 2006)]).fit()
panelD = sm.OLS.from_formula('y2 ~ post + C(year) + C(unit)', 
                         data=Data[(Data['unit'] != 1) & (Data['year'] > 2002)]).fit()
# 2x2 Betas
bkUk = panelA.params["post"]
bkUl = panelB.params["post"]
bklk = panelC.params["post"]
bkll = panelD.params["post"]
# Share of time treated
Dk = Data[Data['unit'] == 3]['post'].mean()
Dl = Data[Data['unit'] == 2]['post'].mean()
# How much treatment varies
VkU = 0.5*0.5*(Dk)*(1-Dk)
VlU = 0.5*0.5*(Dl)*(1-Dl) 
Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
VD   = (sm.OLS.from_formula('post ~ C(unit) + C(year)', 
                           data=Data).fit().resid**2).mean()
# Share of sample
nk   = 1/3
nl   = 1/3
nu   = 1/3
# Weights
wkUk = (((nk + nu)**2)*VkU)/VD
wkUl = (((nl + nu)**2)*VlU)/VD
wklk = ((((nk + nl)*(1-Dl))**2)*Vklk)/VD
wkll = ((((nk + nl)*Dk)**2)*Vkll)/VD
# Tau
tau = bkUk*wkUk + bkUl*wkUl + bklk*wklk + bkll*wkll
print(tau)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data['y1_c'] = 2 + (Data['year'] - 2000) * 0.2 + 1 * Data['unit'] + 0 * Data['post'] * Data['unit'] + 0 * Data['post'] * Data['unit'] * (Data['time'])

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
[Fig4, ax] = plt.subplots(1,2)
### Unit 2
PanelA = sns.lineplot(data=Data[Data['unit'] == 2], x = 'year', y = 'y1',
                      color = 'blue', size = 1, ax = ax[0])
PanelA = sns.lineplot(data = Data[Data['unit'] == 2], x = 'year', y = 'y1_c',
                      color = 'red', size = 1, ax = ax[0], linestyle = 'dashed')
PanelA.legend([],[],frameon=False)
PanelA.set_yticks([4, 5, 6, 7, 8])
PanelA.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelA.set_ylabel("Y")
PanelA.set_xlabel("Year")
PanelA.set_title("(a) Unit 2 Outcome and Countefactual", y = -0.25)
### Unit 3
PanelB = sns.lineplot(data=Data[Data['unit'] == 3], x = 'year', y = 'y1',
                      color = 'blue', size = 1, ax = ax[1])
PanelB = sns.lineplot(data = Data[Data['unit'] == 3], x = 'year', y = 'y1_c',
                      color = 'red', size = 1, ax = ax[1], linestyle = 'dashed')
PanelB.legend([],[],frameon=False)
PanelB.set_yticks([5, 6, 7, 8, 9, 10])
PanelB.set_xticks([2000, 2002, 2004, 2006, 2008])
PanelB.set_ylabel("Y")
PanelB.set_xlabel("Year")
PanelB.set_title("(b) Unit 3 Outcome and Countefactual", y = -0.25)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data['Delta_st'] = np.where(Data['post'] == 1, Data['y1'] - Data['y1_c'],
                            np.nan)
Data[Data['post'] == 1][['y1', 'y1_c', 'unit', 'year', 'Delta_st']]

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
auxreg = sm.OLS.from_formula('post ~ C(year) + C(unit)',
                             data=Data).fit()
Data['eps_st'] = auxreg.resid
Data['eps_st'] = np.where(Data['post'] != 1, np.nan, Data['eps_st'])
Data['w_st'] = Data['eps_st'] / Data['eps_st'].sum()
print(round(Data[Data['post'] == 1][['y1', 'y1_c', 'unit', 'year', 'Delta_st', 'w_st']], 6))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
print("de Chaisemartin and Xavier D'Haultfoeuille's decomposition returns an estimates of: " + str((Data['Delta_st'] * Data['w_st']).sum()))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data['y2_c'] = 2 + (Data['year'] - 2000) * 0.2 + 1 * Data['unit'] + 0 * Data['post'] * Data['unit'] + 0 * Data['post'] * Data['unit'] * (Data['time'])
Data['Delta_st2'] = np.where(Data['post'] == 1, Data['y2'] - Data['y2_c'],
                            np.nan)
print(round(Data[Data['post'] == 1][['y2', 'y2_c', 'unit', 'year', 'Delta_st', 'w_st']], 6))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
print("de Chaisemartin and Xavier D'Haultfoeuille's decomposition returns an estimates of: " + str((Data['Delta_st2'] * Data['w_st']).sum()))

# ---- Code Call-out 4.3(a): Event study and Interaction-weighted Estimators
import pandas as pd
data = pd.read_csv("data/Stevenson_Wolfers_2006.csv")
print(len(data))
print(data.head())

# ---- Code Call-out 4.3(a): Event study and Interaction-weighted Estimators
data["timeToTreat"] = data["year"] - data["_nfd"]
data[["year", "_nfd", "timeToTreat"]].head(10)

# ---- Panel Event Study Model
data['timeToTreat'].unique()

# ---- Panel Event Study Model
# Generate dummies
dummies_timeToTreat = pd.get_dummies(data['timeToTreat']).astype(int)

# Generate function to rename columins
def ren_cols(col):
    if col < 0:
        return 'Lead' + str(abs(int(col)))
    else:
        return 'Lag' + str(int(col))

# Rename the columns
dummies_timeToTreat.columns = [ren_cols(col) for col in dummies_timeToTreat.columns]

# Join to the original data frame
data = pd.concat([data, dummies_timeToTreat], axis = 1)
data[["year", "_nfd", "timeToTreat", "Lead7", "Lead6", "Lead5"]].head(5)

# ---- Panel Event Study Model
from regpyhdfe import Regpyhdfe
EventStudy = Regpyhdfe(df = data, target = 'asmrs', 
                       predictors = ['Lead21', 'Lead20', 'Lead19', 'Lead18',
                                     'Lead17', 'Lead16', 'Lead15', 'Lead14',
                                     'Lead13', 'Lead12', 'Lead11', 'Lead10',
                                     'Lead9', 'Lead8', 'Lead7', 'Lead6', 'Lead5',
                                     'Lead4', 'Lead3', 'Lead2', 'Lag0', 'Lag1',
                                     'Lag2', 'Lag3', 'Lag4', 'Lag5', 'Lag6',
                                     'Lag7', 'Lag8', 'Lag9', 'Lag10', 'Lag11',
                                     'Lag12', 'Lag13', 'Lag14', 'Lag15', 'Lag16',
                                     'Lag17', 'Lag18', 'Lag19', 'Lag20', 'Lag21',
                                     'Lag22', 'Lag23', 'Lag24', 'Lag25', 'Lag26',
                                     'Lag27', 'pcinc', 'asmrh', 'cases'],
                       absorb_ids=['stfips', 'year'],
                       cluster_ids=['stfips']).fit()
print(EventStudy.summary2())

# ---- Panel Event Study Model
params = pd.DataFrame({'Estimate': EventStudy.params,
                       'Std. Err': EventStudy.bse*1.96})
params = params.drop(['pcinc', 'asmrh', 'cases'])
# Create df
plot_df = pd.concat([params.loc['Lead21':'Lead2'], 
                     pd.DataFrame({'Estimate': 0, 'Std. Err': 0},
                                  index=['Lead1']),
                     params.loc['Lag0':'Lag27']])
plot_df['Time'] = list(range(-21,28))
# Graph
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()
ES = plot_df.plot(x = 'Time', y = 'Estimate', yerr = 'Std. Err', kind='scatter',
                  marker='o', facecolor='none', s=25, color='black')
ES.set_xlabel('Time to Treatment')
ES.set_ylabel('Suicide per 1m Woman')
ES.axvline(-1, color = 'black', alpha=0.5)
ES.axhline(0, color = 'red')
plt.show()

# ---- Interaction-weighted Estimator
dummies_Cohort = pd.get_dummies(data['_nfd'].astype('Int64'), 
                                prefix = 'E', prefix_sep = '').astype(int)
data = pd.concat([data, dummies_Cohort], axis = 1)

# ---- Interaction-weighted Estimator
# Create the data frame for all interactions
for e in dummies_Cohort.columns:
    for ell in dummies_timeToTreat.drop(columns = 'Lead1').columns:
        if (e == "E1969") & (ell == 'Lead21'):
            dummies_CATT = pd.DataFrame(dummies_Cohort.loc[:,e] *
                                        dummies_timeToTreat.loc[:,ell])
        else:
            dummies_CATT = pd.concat([dummies_CATT,
                                      dummies_Cohort.loc[:,e] *
                                      dummies_timeToTreat.loc[:,ell]], axis = 1)

# Create colnames
colnames = []
for e in dummies_Cohort.columns:
    for ell in dummies_timeToTreat.drop(columns = 'Lead1').columns:
        colnames.append(str(e) + "_" + str(ell))

# Assign colnames
dummies_CATT.columns = colnames

# ---- Interaction-weighted Estimator
dummies_CATT = dummies_CATT.loc[:,dummies_CATT.mean() != 0]
len(dummies_CATT.columns)

# ---- Interaction-weighted Estimator
CATT_eldf = pd.concat([dummies_CATT, 
                       data[['pcinc', 'asmrh', 'cases', 'year', 'stfips',
                             'asmrs']]], axis=1)
CATT_el = Regpyhdfe(df = CATT_eldf, target = 'asmrs', 
                       predictors = list(CATT_eldf.loc[:,'E1969_Lead5':'cases'].columns),
                       absorb_ids=['stfips', 'year'],
                       cluster_ids=['stfips']).fit()

# ---- Interaction-weighted Estimator
CATT_el.params[0:9]

# ---- Interaction-weighted Estimator
# Matrix to store delta_{e,l}
deltas = pd.DataFrame(index = dummies_timeToTreat.columns,
                      columns = dummies_Cohort.columns)

# Function to fetch coefficient safely
import numpy as np
def fetch_coefficient(e, l):
    if l == -1:
        return 0
    elif l < -1:
        Catt_searched = 'E' + str(int(e)) + '_Lead' + str(abs(int(l)))
    else:
        Catt_searched = 'E' + str(int(e)) + '_Lag' + str(int(l))
    try:
        Value = CATT_el.params[Catt_searched]
    except:
        Value = np.nan
    return Value

# Get unique cohorts and relative times
cohorts = sorted(data['_nfd'].unique().astype(int))[1:]
ells = np.arange(-21, 28, 1)

# Fill the deltas matrix
for i in cohorts:
    print('----------------------------------------------------------')
    print('Cohort E = ' + str(i))
    for j in ells:
        if j < 0:
            #print('Relative time ' + str(j) + '. This is Lead ' + str(abs(j)))
            deltas.loc['Lead' + str(abs(int(j))), 'E' + str(int(i))] = fetch_coefficient(e = i, l = j)
        else:
            #print('Relative time ' + str(j) + '. This is Lag ' + str(j))
            deltas.loc['Lag' + str(int(j)), 'E' + str(int(i))] = fetch_coefficient(e = i, l = j)
        #print('----')

# Display the coefficients in a nice tabular output
from IPython.display import Markdown
from tabulate import tabulate
Markdown(tabulate(deltas))

# ---- Interaction-weighted Estimator
# Matrix to store results
w1 = pd.DataFrame(index = dummies_timeToTreat.columns,
                  columns = dummies_Cohort.columns)
# Statsmodels for simple OLS
import statsmodels.api as sm

# For each cohort
for e in dummies_Cohort.columns:
    # Regress the cohort in indicated column on relative period dummies
    aux_model = sm.OLS(endog = dummies_Cohort.loc[:,e],
                       exog = dummies_timeToTreat.drop(columns = 'Lead1')).fit()
    # Assign the estimated coefficients that are the weights
    w1.loc['Lead21':'Lead2', e] =  aux_model.params['Lead21':'Lead2'].values
    w1.loc['Lag0':'Lag27', e] =  aux_model.params['Lag0':'Lag27'].values
    # Note those with 0 value really are relative periods for which the cohort doesn't
    # exist, so can be assignad as missing in order to follow Sun and Abraham Table 3
    w1.loc[:,e][w1.loc[:,e] == 0] = float('nan')
# Now the base period l = -1 replace for 0s
w1.loc['Lead1', :] = 0
w1.head()

# ---- Interaction-weighted Estimator
ws = w1
Markdown(tabulate(ws))

# ---- Interaction-weighted Estimator
delta_l = (deltas * ws).sum(axis = 1)
coefs = pd.DataFrame(index = dummies_timeToTreat.columns,
                     columns = ['IW', 'ES'])
for l in dummies_timeToTreat.columns:
    coefs.loc[l, 'IW'] = delta_l[l]
    if l == 'Lead1':
        coefs.loc[l, 'ES'] = 0
    else:
        coefs.loc[l, 'ES'] = EventStudy.params[l]
Markdown(tabulate(coefs))

# ---- Interaction-weighted Estimator
# Upload data
data = pd.read_csv("data/Stevenson_Wolfers_2006.csv")

# Library load
import paneleventstudy

# Check balance in panel
paneleventstudy.balancepanel(data = data, group = 'stfips', event = 'post', 
                             calendartime = 'year')

# ---- Interaction-weighted Estimator
# Replace mistaken post values
data['post'] = np.where(np.isnan(data['_nfd']), 0, data['post'])

# Identify controls units
data = paneleventstudy.identifycontrols(data = data, group = 'stfips', 
                                 event = 'post')

# Check new dataframe
data.head()

# ---- Interaction-weighted Estimator
# Create string unit id
data['stfips_s'] = data['stfips'].astype(str)

# Generate relative time to treatment
data = paneleventstudy.genreltime(data = data, group = 'stfips_s', event = 'post',
                                  calendartime = 'year', reltime = 'reltime',
                                  check_balance=False)

# ---- Interaction-weighted Estimator
data = paneleventstudy.gencohort(data = data, group = 'stfips_s', event = 'post',
                                 calendartime = 'year', cohort = 'cohort',
                                 check_balance=False)

# ---- Interaction-weighted Estimator
data = paneleventstudy.gencalendartime_numerics(data = data, group = 'stfips_s', 
                                                event = 'post', calendartime = 'year',
                                                calendartime_numerics = 'ct')

# ---- Interaction-weighted Estimator
# Implement IW estimator
IW = paneleventstudy.interactionweighted_eventstudy(data = data, 
                                                    outcome = 'asmrs',
                                                    event = 'post', 
                                                    group = 'stfips_s',
                                                    cohort = 'cohort',
                                                    reltime = 'reltime',
                                                    calendartime = 'ct',
                                                    covariates = ['pcinc',
                                                                  'asmrh',
                                                                  'cases'],
                                                    vcov_type = 'clustered')

# Create a function to rename index in IW
def ren_rows(idx):
    if idx < 0:
        return f'Lead{-idx}'
    else:
        return f'Lag{idx}'

# Rename index in IW
IW.index = IW.index.map(ren_rows)

# Left join to coefs
coefs = coefs.join(IW['parameter']).rename(columns = {'parameter': 'paneleventstudy IW'})

# Assign 0 to Lead 1
coefs.loc['Lead1', 'paneleventstudy IW'] = 0

# Print the table
Markdown(tabulate(coefs[['IW', 'paneleventstudy IW']]))

# ---- Interaction-weighted Estimator
# Add to plot data frame
plot_df['IW Estimate'] = IW['parameter']
plot_df['IW StdErr95%'] = IW['upper'] - IW['parameter']

# Plot
plt.figure(figsize=(10,6))
plt.errorbar(plot_df['Time'], plot_df['Estimate'], yerr = plot_df['Std. Err'],
             fmt = 'o', color='black', label='Panel Event Study')
plt.errorbar(plot_df['Time']+0.4, plot_df['IW Estimate'], 
             yerr = plot_df['IW StdErr95%'], fmt = 'o', color = 'blue', 
             label='IW')
plt.axvline(-1, color = 'black', alpha=0.5)
plt.axhline(0, color = 'red')
plt.xlabel('Time to Treatment')
plt.ylabel('Suicides per 1m Woman')
plt.legend()
plt.grid(True)
plt.show()

# ---- Code Call-Out 4.3(b): Alternative time-varying treatment effects
import pandas as pd
data = pd.read_csv("data/Stevenson_Wolfers_2006.csv")

# ---- Sun and Abraham (2021)’s Event Study Analogue
import numpy as np
import paneleventstudy

data['post'] = np.where(np.isnan(data['_nfd']), 0, data['post'])

paneleventstudy.balancepanel(data = data, group = 'stfips', event = 'post', 
                             calendartime = 'year')
data = paneleventstudy.identifycontrols(data = data, group = 'stfips', 
                                 event = 'post')
data['stfips_s'] = data['stfips'].astype(str)
data = paneleventstudy.genreltime(data = data, group = 'stfips_s', event = 'post',
                                  calendartime = 'year', reltime = 'reltime',
                                  check_balance=False)
data = paneleventstudy.gencohort(data = data, group = 'stfips_s', event = 'post',
                                 calendartime = 'year', cohort = 'cohort',
                                 check_balance=False)
data = paneleventstudy.gencalendartime_numerics(data = data, group = 'stfips_s', 
                                                event = 'post', calendartime = 'year',
                                                calendartime_numerics = 'ct')
IW = paneleventstudy.interactionweighted_eventstudy(data = data, 
                                                    outcome = 'asmrs',
                                                    event = 'post', 
                                                    group = 'stfips_s',
                                                    cohort = 'cohort',
                                                    reltime = 'reltime',
                                                    calendartime = 'ct',
                                                    covariates = [],
                                                    vcov_type = 'clustered')

# ---- Sun and Abraham (2021)’s Event Study Analogue
# Store point estimates: leads -6 to -2, then 0 for period -1, then lags 0 to 15
SA_b = np.concatenate([IW.loc[-6:-2, 'parameter'].values,
                       [0],
                       IW.loc[0:15, 'parameter'].values])

# Back-calculate SE from CI bounds, then square for variance
SA_v = np.concatenate([((IW.loc[-6:-2, 'upper'] - IW.loc[-6:-2, 'parameter']) / 1.96).values**2,
                       [0],
                       ((IW.loc[0:15, 'upper'] - IW.loc[0:15, 'parameter']) / 1.96).values**2])

SA_df = pd.DataFrame({'SA_b': SA_b, 'SA_v': SA_v})

# ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
import rpy2
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
from rpy2.robjects.packages import importr
from rpy2.robjects.conversion import localconverter

# Load required packages (polar is required by DIDmultiplegtDYN)
polars = importr('polars')
DIDmultiplegtDYN = importr('DIDmultiplegtDYN')

# pass Pandas data frame to a version for R
with localconverter(pandas2ri.converter):
    aux = pandas2ri.py2rpy(data)

did = DIDmultiplegtDYN.did_multiplegt_dyn(df = aux, 
                                          outcome = 'asmrs', 
                                          group = '_nfd', 
                                          time = 'year', 
                                          treatment = 'post', 
                                          effects = 15.0, 
                                          placebo = 10.0, 
                                          cluster = 'stfips',
                                          graph_off = True,
                                          dont_drop_larger_lower = True)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
coef = did.rx2("coef")
b    = np.array(coef.rx2("b"))
vcov = np.array(coef.rx2("vcov"))
se   = np.sqrt(np.diag(vcov))

# Effects are indices 0..14, Placebos are indices 15..24
# Build dCDH for periods -6 to 15 (22 rows)
dCDH_b = []
dCDH_v = []

for i in range(-6, 16):
    if i == 0:
        dCDH_b.append(0.0)   # reference period
        dCDH_v.append(0.0)
    elif i > 0:
        # Effect_i is at index i-1
        dCDH_b.append(b[i - 1])
        dCDH_v.append(se[i - 1]**2)
    else:
        # Placebo_abs(i) is at index 15 + abs(i) - 1
        dCDH_b.append(b[15 + abs(i) - 1])
        dCDH_v.append(se[15 + abs(i) - 1]**2)

dCDH_df = pd.DataFrame({'dCDH_b': dCDH_b, 'dCDH_v': dCDH_v})

# ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
from differences import ATTgt
#differences requires old np.NaN
np.NaN = np.nan

csdata = data.set_index(['stfips', 'year'])
att_gt = ATTgt(data=csdata, cohort_name='_nfd')
att_gt.fit(formula='asmrs')

CS = att_gt.aggregate('event')

# ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
# Extract for periods -6 to 15 (22 rows)
CS_b = CS.loc[-6:15, ('EventAggregation', '', 'ATT')].values
CS_v = CS.loc[-6:15, ('EventAggregation', 'analytic', 'std_error')].values**2

CS_df = pd.DataFrame({'CS_b': CS_b, 'CS_v': CS_v})

# ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
import rpy2.robjects as ro

# Prepare data: replace NaN with 5000 for never-treated units
data['_nfd2'] = data['_nfd'].fillna(5000)


# Convert to R dataframe
with localconverter(pandas2ri.converter):
    aux = pandas2ri.py2rpy(data)


# Estimate BJS
didimputation = importr("didimputation")
BJS = didimputation.did_imputation(data = aux,
                                   yname = 'asmrs',
                                   gname = '_nfd2',
                                   tname = 'year',
                                   idname = 'stfips',
                                   horizon = ro.IntVector(range(0, 16)),
                                   pretrends = ro.IntVector(range(-10, 0)))

# ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
# Convert output to pandas and extract estimates
with localconverter(pandas2ri.converter):
    BJS_pd = pandas2ri.rpy2py(BJS)

BJS_pd = BJS_pd.set_index('term')

periods = [str(i) for i in range(-6, 16)]
BJS_b = BJS_pd.loc[periods, 'estimate'].values
BJS_v = BJS_pd.loc[periods, 'std.error'].values**2

BJS_df = pd.DataFrame({'BJS_b': BJS_b, 'BJS_v': BJS_v})

# ---- Bringing things together and visualising all estimates
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import norm

# Generate time to treatment (-6 to 15)
time = np.arange(-6, 16)

# Combine all estimates and variances into a single DataFrame
plot_df = pd.DataFrame({
    'time':     time,
    'SA_b':     SA_df['SA_b'].values,
    'SA_v':     SA_df['SA_v'].values,
    'dCDH_b':   dCDH_df['dCDH_b'].values,
    'dCDH_v':   dCDH_df['dCDH_v'].values,
    'CS_b':     CS_df['CS_b'].values,
    'CS_v':     CS_df['CS_v'].values,
    'BJS_b':    BJS_df['BJS_b'].values,
    'BJS_v':    BJS_df['BJS_v'].values
})

# Generate 95% CIs
for est in ['SA', 'dCDH', 'CS', 'BJS']:
    plot_df[f'{est}_UpperCI'] = plot_df[f'{est}_b'] + norm.ppf(0.975) * np.sqrt(plot_df[f'{est}_v'])
    plot_df[f'{est}_LowerCI'] = plot_df[f'{est}_b'] + norm.ppf(0.025) * np.sqrt(plot_df[f'{est}_v'])

# Displace times for visual separation
plot_df['SA_time']   = plot_df['time'] - 0.2
plot_df['dCDH_time'] = plot_df['time'] - 0.1
plot_df['CS_time']   = plot_df['time'] + 0.1
plot_df['BJS_time']  = plot_df['time'] + 0.2

# Plot
sns.set_theme(style='whitegrid')
fig, ax = plt.subplots(figsize=(10, 6))

palette = {
    'SA':   'indianred',
    'dCDH': 'navy',
    'CS':   'forestgreen',
    'BJS':  'darkorange'
}
markers = {
    'SA':   'o',
    'dCDH': 'D',
    'CS':   '^',
    'BJS':  's'
}
labels = {
    'SA':   'Sun & Abraham',
    'dCDH': "de Chaisemartin & D'Haultfoeuille",
    'CS':   "Callaway & Sant'Anna",
    'BJS':  'Borusyak et al.'
}

for est in ['SA', 'dCDH', 'CS', 'BJS']:
    t = plot_df[f'{est}_time']
    # CIs
    ax.vlines(t, plot_df[f'{est}_LowerCI'], plot_df[f'{est}_UpperCI'],
              color=palette[est], linewidth=1)
    ax.hlines(plot_df[f'{est}_UpperCI'], t - 0.05, t + 0.05,
              color=palette[est], linewidth=1)
    ax.hlines(plot_df[f'{est}_LowerCI'], t - 0.05, t + 0.05,
              color=palette[est], linewidth=1)
    # Point estimates
    ax.scatter(t, plot_df[f'{est}_b'], color=palette[est],
               marker=markers[est], s=30, label=labels[est], zorder=3)

# Reference lines
ax.axvline(-1, color='red', linestyle='dashed', linewidth=1)
ax.axhline(0,  color='black', linestyle='solid', linewidth=1)

# Labels and legend
ax.set_xlabel('Time To Treatment')
ax.set_ylabel('ATT')
ax.set_title("Event study estimators in Stevenson & Wolfers (2006)")
ax.legend(ncol=2, loc='lower center', bbox_to_anchor=(0.5, -0.2), frameon=False)

plt.tight_layout()
plt.show()

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
import pandas as pd
df = pd.read_csv("data/Abadie_et_al_2010.csv")
df

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
from pysyncon import Dataprep, Synth

dataprep = Dataprep(
    foo=df,
    predictors=[],
    predictors_op="mean",
    time_predictors_prior=range(1970, 1989),
    special_predictors=[
        ("cigsale", [1970], "mean"),
        ("cigsale", [1971], "mean"),
        ("cigsale", [1972], "mean"),
        ("cigsale", [1973], "mean"),
        ("cigsale", [1974], "mean"),
        ("cigsale", [1975], "mean"),
        ("cigsale", [1976], "mean"),
        ("cigsale", [1977], "mean"),
        ("cigsale", [1978], "mean"),
        ("cigsale", [1979], "mean"),
        ("cigsale", [1980], "mean"),
        ("cigsale", [1981], "mean"),
        ("cigsale", [1982], "mean"),
        ("cigsale", [1983], "mean"),
        ("cigsale", [1984], "mean"),
        ("cigsale", [1985], "mean"),
        ("cigsale", [1986], "mean"),
        ("cigsale", [1987], "mean"),
        ("cigsale", [1988], "mean"),
    ],
    dependent="cigsale",
    unit_variable="state_name",
    time_variable="year",
    treatment_identifier="California",
    controls_identifier=df[df['state_name'] != 'California']['state_name'].unique().tolist(),
    time_optimize_ssr=range(1970, 1989),
)

# Fit synthetic control model
synth = Synth()
synth.fit(dataprep=dataprep, optim_method="Nelder-Mead", optim_initial="equal")

# Visualize the Synthetic Control
synth.path_plot(time_period=range(1970, 2000), treatment_time=1989)

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
synth.weights()

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
import synthdid
from synthdid.synthdid import Synthdid
from matplotlib import pyplot as plt
import numpy as np

df['treated'] = ((df['state_name']=='California') & (df['year'] >= 1989)).astype(int)
print(Synthdid(df, "state_name", "year", "treated", "cigsale").fit().vcov().summary().summary2)

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit().plot_outcomes())
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit().plot_weights())

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit(synth=True, omega_intercept=False).plot_outcomes(wtplot = False))
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit(synth=True, omega_intercept=False).plot_weights())

# ---- Code Call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit(did=True).plot_outcomes())
plt.show(Synthdid(df, "state_name", "year", "treated", "cigsale").fit(did=True).plot_weights())
