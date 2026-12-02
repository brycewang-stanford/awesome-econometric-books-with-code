# ---- 14.4.1 Distance Matching with Multiple Matching VariablesCopy link
import pandas as pd
import numpy as np
# The more-popular matching tools in sklearn
# are more geared towards machine learning than statistical inference
from causalinference.causal import CausalModel
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# Get our outcome, treatment, and matching variables
# We need these as numpy arrays
Y = br['responded'].to_numpy()
D = br['leg_black'].to_numpy()
X = br[['medianhhincom', 'blackpercent', 'leg_democrat']].to_numpy()

# Set up our model
M = CausalModel(Y, D, X)

# Fit, using Mahalanobis distance
M.est_via_matching(weights = 'maha', matches = 1)

print(M.estimates)
# Note it automatically calcultes average treatments on
# average, on treated, and on untreated/control (ATC)

# ---- 14.4.1 Distance Matching with Multiple Matching VariablesCopy link
import pandas as pd
import statsmodels.formula.api as smf
# The cem package is iffy so we will do this by hand
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# Create bins for our continuous matching variables
# cut creates evenly spaced bins
# while qcut cuts based on quantiles
br = (br.assign(inc_bins = pd.cut(br['medianhhincom'], 6)
              ,bp_bins = pd.cut(br['blackpercent'], 6)))

# Count how many treated and control observations
# are in each bin, dropping 0s created as placeholders
treated = (br.query('leg_black == 1')
           .groupby(['inc_bins','bp_bins','leg_democrat'])
            .size().to_frame('treated').query('treated > 0'))
control = (br.query('leg_black == 0')
           .groupby(['inc_bins','bp_bins','leg_democrat'])
            .size().to_frame('control').query('control > 0'))

# Merge those counts back in
br = (br.join(treated, on = ['inc_bins','bp_bins','leg_democrat'])
      .join(control, on = ['inc_bins','bp_bins','leg_democrat']))

# For treated obs, weight is 1 if there are any control matches
br['weight'] = 0
br.loc[(br['leg_black'] == 1) & (br['control'] > 0), 'weight'] = 1
# For control obs, weight depends on total number of treated and control
# obs that found matches
totalcontrols = sum(br.loc[br['leg_black']==0]['treated'] > 0)
totaltreated = sum(br.loc[br['leg_black']==1]['control'] > 0)
# Then, control weights are treated/control in the bin,
# times control/treated overall
br['controlweights'] = (br['treated']/br['control']
)*(totalcontrols/totaltreated)
br.loc[(br['leg_black'] == 0), 'weight'] = br['controlweights']

# Now, use the weights to estimate the effect
m = smf.wls(formula = 'responded ~ leg_black',
weights = br['controlweights'],
data = br).fit()

m.summary()

# ---- 14.5 Propensity Score Weighting with Multiple Matching VariablesCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as sm
# The more-popular matching tools in sklearn
# are more geared towards machine learning than statistical inference
from causalinference.causal import CausalModel
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# Get our outcome, treatment, and matching variables as numpy arrays
Y = br['responded'].to_numpy()
D = br['leg_black'].to_numpy()
X = br[['medianhhincom', 'blackpercent', 'leg_democrat']].to_numpy()

# Set up our model
M = CausalModel(Y, D, X)

# Estimate the propensity score using logit
M.est_propensity()

# Trim the score with improved algorithm trim_s to improve balance
M.trim_s()

# If we want to use the scores elsewhere, export them
# (we could have also done this with sm.Logit)
br['ps'] = M.propensity['fitted']

# We can estimate the effect directly (note this uses "doubly robust" methods
# as will be later described, which is why it doesn't match the sm.wls result)
M.est_via_weighting()

print(M.estimates)

# Or we can do our own weighting
br = br.assign(ipw = lambda x: x.leg_black*(1/x.ps)
               + (1-x.leg_black)*(1/(1-x.ps)))

# Now, use the weights to estimate the effect (this will produce 
# incorrect standard errors unless we bootstrap the whole process,
# as in the doubly robust section later, or the Simulation chapter)
m = sm.wls(formula = 'responded ~ leg_black',
weights = br['ipw'],data = br).fit()

m.summary()

# ---- 14.6.3 BalanceCopy link
import pandas as pd
import numpy as np
import seaborn as sns
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# Let's check the raw pre-matching balance of a given matching variable
fig1 = sns.kdeplot(data = br, 
x = 'medianhhincom',
hue = 'leg_black',
common_norm = False)
fig1.plot()

# Start the new plot
fig1.get_figure().clf()

# Add weights from any weighting method to check post-matching density
# Here we have the ipw variable from our propensity score matching
# in previous code blocks (make sure you run those first!)
fig2 = sns.kdeplot(data = br, x = 'medianhhincom',
hue = 'leg_black', common_norm = False, weights = 'ipw')
fig2.plot()

# ---- 14.7.2 Combining Matching and RegressionCopy link
import pandas as pd
import statsmodels.formula.api as smf
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# This copies the CEM code from the CEM section
# See that section's code for comments and notes
br = (br.assign(inc_bins = pd.qcut(br['medianhhincom'], 6),
                bp_bins = pd.qcut(br['blackpercent'], 6)))
treated = (br.query('leg_black == 1')
           .groupby(['inc_bins','bp_bins','leg_democrat'])
            .size().to_frame('treated').query('treated > 0'))
control = (br.query('leg_black == 0')
           .groupby(['inc_bins','bp_bins','leg_democrat'])
            .size().to_frame('control').query('control > 0'))

# Merge the counts back in
br = (br.join(treated, on = ['inc_bins','bp_bins','leg_democrat'])
      .join(control, on = ['inc_bins','bp_bins','leg_democrat']))

# Create weights
br['weight'] = 0
br.loc[(br['leg_black'] == 1) & (br['control'] > 0), 'weight'] = 1
totalcontrols = sum(br.loc[br['leg_black']==0]['treated'] > 0)
totaltreated = sum(br.loc[br['leg_black']==1]['control'] > 0)
br['controlweights'] = (br['treated']/br['control']
)*(totalcontrols/totaltreated)
br.loc[(br['leg_black'] == 0), 'weight'] = br['controlweights']

# Now, use the weights to estimate the effect
m = smf.wls(formula = '''responded ~ leg_black*treat_out + 
nonblacknonwhite + black_medianhh + white_medianhh + 
statessquireindex + totalpop + urbanpercent''',
weights = br['weight'],
data = br).fit()
m.summary()

# ---- 14.7.2 Combining Matching and RegressionCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from causaldata import black_politicians
br = black_politicians.load_pandas().data

# As mentioned, est_via_weighting from causalinference already does 
# doubly robust estimation but it's a different kind! 
# Let's do Wooldridge here.
def ipwra(br):
    # Estimate propensity
    m = smf.logit('leg_black ~ medianhhincom + blackpercent + leg_democrat', 
    data = br)
    # Get fitted values and turn them into probabilities
    m = m.fit().fittedvalues
    br['ps'] = np.exp(m)/(1+np.exp(m))

    # Trim observations outside of treated range
    minrange = np.min(br.loc[br['leg_black']==1, 'ps'])
    maxrange = np.max(br.loc[br['leg_black']==1, 'ps'])
    br = br.loc[(br['ps'] >= minrange) & (br['ps'] <= maxrange)]

    # Get inverse probability score
    br = br.assign(ipw = lambda x: x.leg_black*(1/x.ps)
                   + (1-x.leg_black)*(1/(1-x.ps)))

    # Regress treated and nontreated separately, 
    # then predict for whole sample 
    mtreat = smf.wls('''responded ~ medianhhincom + 
    blackpercent + leg_democrat''',
    weights = br.loc[br['leg_black'] == 1, 'ipw'], 
    data = br.loc[br['leg_black'] == 1])
    mcontrol = smf.wls('''responded ~ medianhhincom + 
    blackpercent + leg_democrat''',
    weights =  br.loc[br['leg_black'] == 0, 'ipw'],
    data = br.loc[br['leg_black'] == 0])

    treat_predict = mtreat.fit().predict(exog = br)
    con_predict = mcontrol.fit().predict(exog = br)

    # Compare means
    diff = np.mean(treat_predict) - np.mean(con_predict)
    return diff

    # And a wrapper function to bootstrap
def ipwra_b(br):
    n = br.shape[0]
    br = br.iloc[np.random.randint(n, size=n)]
    diff = ipwra(br)
    return diff

# Run once on the original data to get our estimate
est = ipwra(br)

# And then a bunch of times to get the sampling distribution
dist = [ipwra_b(br) for i in range(0,2000)]

# Our estimate
est
# and its standard error
np.std(dist)
