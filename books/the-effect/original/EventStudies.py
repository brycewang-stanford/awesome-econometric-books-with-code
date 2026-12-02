# ---- 17.2.1 Event Studies in the Stock MarketCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
import seaborn.objects as so
import matplotlib.pyplot as plt
from causaldata import google_stock
goog = google_stock.load_pandas().data

# Create estimation data set
goog['Date'] = pd.to_datetime(goog['Date'])
est_data = goog.loc[(goog['Date'] >= '2015-05-01') & 
(goog['Date'] < '2015-07-31')] 

# And observation data
obs_data = goog.loc[(goog['Date'] >= '2015-08-06') & 
(goog['Date'] < '2015-08-24')] 

# Estimate a model predicting stock price with market return
m = smf.ols('Google_Return ~ SP500_Return', data = est_data).fit()

# Get AR
goog_return = np.mean(est_data['Google_Return'])
obs_data = (obs_data
    # Using mean of estimation return
    .assign(AR_mean = lambda x: x['Google_Return'] - goog_return,
    # Then comparing to market return
    AR_market = lambda x: x['Google_Return'] - x['SP500_Return'],
    # Then using model fit with estimation data
    risk_pred = lambda x: m.predict(x),
    AR_risk = lambda x: x['Google_Return'] - x['risk_pred']))

# Graph the results. The fig parts are necessary to add ref lines
fig = plt.figure()
(so.Plot(obs_data, x = 'Date', y = 'AR_risk').add(so.Line()).on(fig).plot())
fig.axes[0].axvline(pd.Timestamp(2015,8,10), linestyle = '--')
fig.axes[0].axhline(0)

# ---- 17.3.1 Event Studies with Multiple Affected GroupsCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
import seaborn.objects as so
import matplotlib.pyplot as plt
# Use a seed to make the results consistent
rng = np.random.default_rng(10)
# Ten groups with ten periods each
id = pd.DataFrame({'id': range(0,10), 'key': 1})
t = pd.DataFrame({'t': range(1,11), 'key': 1})
d = id.merge(t, on = 'key')
# Add an event in period 6 with a one-period effect
d['Y'] = rng.normal(0,1,100) + 1*(d['t'] == 6)

# Estimate our model using time 5 as reference
m = smf.ols('Y~C(t, Treatment(reference = 5))', data = d)

# Fit with SEs clustered at the group level
m = m.fit(cov_type = 'cluster',cov_kwds={'groups': d['id']})

# Get coefficients and CIs 
# The original table will have an intercept up top
# But we'll overwrite it with our 5 reference
p = pd.DataFrame({'t': [5,1,2,3,4,6,7,8,9,10],
    'b': m.params, 'se': m.bse, 
    'ci_top': list(m.conf_int().iloc[:,1]),
    'ci_bottom': list(m.conf_int().iloc[:,0])})
# Add our period-5 zero
p.iloc[0] = [5, 0, 0, 0, 0]

# Plot the estimates as connected lines with error bars
fig = plt.figure()
(so.Plot(p, x = 't', y = 'b', ymax = 'ci_top', ymin = 'ci_bottom')
 .on(fig).add(so.Line()).add(so.Range()).plot())
fig.axes[0].axvline(5, linestyle = '--')
fig.axes[0].axhline(0)
