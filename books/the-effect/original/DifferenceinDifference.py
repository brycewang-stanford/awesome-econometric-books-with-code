# ---- 18.2.1 Two-Way Fixed EffectsCopy link
import pandas as pd
import linearmodels as lm
from causaldata import organ_donations
od = organ_donations.load_pandas().data

# Create Treatment Variable
od = (od.assign(After = lambda x: x.Quarter_Num > 3,
    California = lambda x: x.State == 'California',
    Treated = lambda x: 1*(x.California & x.After)))
# Set our individual and time (index) for our data
od = od.set_index(['State','Quarter_Num'])

mod = lm.PanelOLS.from_formula('''Rate ~ 
Treated + EntityEffects + TimeEffects''',od)

# Specify clustering when we fit the model
clfe = mod.fit(cov_type = 'clustered', cluster_entity = True)
print(clfe)

# ---- 18.2.3 Supporting the Parallel Trends AssumptionCopy link
import pandas as pd
import linearmodels as lm
from causaldata import organ_donations
od = organ_donations.load_pandas().data

# Keep only pre-treatment data
od = (od.query('Quarter_Num <= 3')
    # Create fake treatment variables      
    .assign(California = lambda x: x.State == 'California',
            FakeAfter1 = lambda x: x.Quarter_Num > 1,
            FakeAfter2 = lambda x: x.Quarter_Num > 2,
            FakeTreat1 = lambda x: 1*(x.California & x.FakeAfter1),
            FakeTreat2 = lambda x: 1*(x.California & x.FakeAfter2)))

# Set our individual and time (index) for our data
od = od.set_index(['State','Quarter_Num'])

# Run the same model as before
# but with our fake treatment variables
mod1 = lm.PanelOLS.from_formula('''Rate ~ 
FakeTreat1 + EntityEffects + TimeEffects''',od)
mod2 = lm.PanelOLS.from_formula('''Rate ~ 
FakeTreat2 + EntityEffects + TimeEffects''',od)

clfe1 = mod1.fit(cov_type = 'clustered', cluster_entity = True)
clfe2 = mod2.fit(cov_type = 'clustered', cluster_entity = True)

print(clfe1)
print(clfe2)

# ---- 18.2.4 Long-Term EffectsCopy link
import pandas as pd
import matplotlib.pyplot as plt
import seaborn.objects as so
import linearmodels as lm
from causaldata import organ_donations
od = organ_donations.load_pandas().data

# Create Treatment Variable
od = od.assign(California = lambda x: x.State == 'California')

# Create our interactions by hand, skipping last one before treatment
for i in [1, 2, 4, 5, 6]:
    name = 'INX'+str(i)
    od[name] = 1*od['California']
    od.loc[od['Quarter_Num'] != i, name] = 0

# Set our individual and time (index) for our data
od = od.set_index(['State','Quarter_Num'])

mod = lm.PanelOLS.from_formula('''Rate ~ INX1 + INX2 + 
INX4 + INX5 + INX6 + EntityEffects + TimeEffects''',od)

# Specify clustering when we fit the model
clfe = mod.fit(cov_type = 'clustered', cluster_entity = True)

# Get coefficients and CIs
res = pd.concat([clfe.params, clfe.std_errors], axis = 1)
# Scale standard error to CI
res['ci_top'] = res['parameter'] + res['std_error']*1.96
res['ci_bottom'] = res['parameter'] - res['std_error']*1.96

# Add our quarter values
res['Quarter_Num'] = [1, 2, 4, 5, 6]
# And add our reference period back in
reference = pd.DataFrame([[0,0,0,3]],
columns = ['parameter', 'ci_bottom', 'ci_top', 'Quarter_Num'])
res = pd.concat([res, reference])

# For plotting, sort and add labels
res = res.sort_values('Quarter_Num')
res['Quarter'] = ['Q42010','Q12011','Q22011',
          'Q32011','Q42011','Q12012']

# Plot the estimates as connected lines with error bars
fig = plt.figure()
(so.Plot(res, x = 'Quarter', y = 'parameter',
         ymin = 'ci_bottom', ymax = 'ci_top')
.on(fig).add(so.Line()).add(so.Range()).plot())
fig.axes[0].axhline(0, linestyle = '--')
