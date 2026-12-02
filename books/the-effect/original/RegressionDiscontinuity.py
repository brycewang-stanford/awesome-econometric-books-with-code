# ---- 20.2.1 Regression Discontinuity with Ordinary Least SquaresCopy link
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn.objects as so
from causaldata import gov_transfers
d = gov_transfers.load_pandas().data

# cut at 0, and 15 places on either side
edges = np.linspace(-.02,.02,31)
d['Bins'] = pd.cut(d['Income_Centered'], bins = edges)

# Mean within bins
binned = d.groupby(['Bins']).agg('mean')

# And plot
fig = plt.figure()
(so.Plot(binned, x = 'Income_Centered', y = 'Support')
 .on(fig).add(so.Line()).plot())
fig.axes[0].axvline(0)

# ---- 20.2.1 Regression Discontinuity with Ordinary Least SquaresCopy link
import numpy as np
import statsmodels.formula.api as smf
from causaldata import gov_transfers
d = gov_transfers.load_pandas().data

# Run the polynomial model
m1 = smf.ols('''Support~Income_Centered*Participation + 
I(Income_Centered**2)*Participation''', d).fit()

# Create the kernel function
def kernel(x):
    # To start at a weight of 1 at x = 0,
    # and impose a bandwidth of .01, we need a "slope" of -1/.01 = 100
    # and to go in either direction use the absolute value
    w = 1 - 100*np.abs(x)
    # if further away than .01, the weight is 0, not negative
    w = np.maximum(0,w)
    return w

# Run the linear model with weights using wls
m2 = smf.wls('Support~Income_Centered*Participation', d,
weights = kernel(d['Income_Centered'])).fit()

m1.summary()
m2.summary()

# ---- 20.2.1 Regression Discontinuity with Ordinary Least SquaresCopy link
import pandas as pd
from rdrobust import rdrobust, rdplot
from causaldata import gov_transfers
gt = gov_transfers.load_pandas().data

# Estimate regression discontinuity and plot it
m = rdrobust(gt['Support'], gt['Income_Centered'], c = 0)
print(m)
# Note, by default, rdrobust and rdplot use different numbers
# of polynomial terms. You can set the p option to standardize them.
rdplot(gt['Support'], gt['Income_Centered'])

# ---- 20.2.2 Fuzzy Regression DiscontinuityCopy link
import pandas as pd
from linearmodels.iv import IV2SLS
from causaldata import mortgages
d = mortgages.load_pandas().data

# Create an above variable as an instrument
# Apply a bandwidth of 12 quarters on either side
d = (d.assign(above = d['qob_minus_kw'] > 0)
     .query('abs(qob_minus_kw) < 12'))

# Now we estimate!
# Add nonwhite, bpl, qob controls
# and instrumnet for the vet_wwko interaction
# with the above-cutoff interaction
m = IV2SLS.from_formula('''home_ownership ~ 
nonwhite + C(bpl) + C(qob) + 
[qob_minus_kw*vet_wwko ~ qob_minus_kw*above]''', data = d)

# With robust standard errors
m.fit(cov_type = 'robust')

# ---- 20.2.2 Fuzzy Regression DiscontinuityCopy link
import pandas as pd
from rdrobust import rdrobust
from causaldata import mortgages
vet = mortgages.load_pandas().data

# It will apply a bandwidth anyway, but having it
# check the whole bandwidth space will be slow. So let's
# pre-limit it to a reasonable range of 12 quarters
vet = vet.query('abs(qob_minus_kw) <= 12')

# Create our matrix of controls with dummies
controls = pd.concat([d[['nonwhite']], 
                  pd.get_dummies(d[['bpl']])], axis = 1)
                  
d['qob'] = pd.Categorical(d['qob'])
# Drop one since we already have full rank with bpl
# (we'd also drop_first with bpl if we did add_constant)
controls = pd.concat([controls, pd.get_dummies(d[['qob']], 
                  drop_first = True)], axis = 1)

# As of this writing, actually adding those controls is
# unworkably slow. But maybe by the time you read this
# you can add them with covs = controls
m = rdrobust(vet['home_ownership'], vet['qob_minus_kw'],
              fuzzy = vet['vet_wwko'], c = 0)
print(m)

# ---- 20.2.4 The Density Discontinuity TestCopy link
import pandas as pd
from rddensity import rddensity
from causaldata import gov_transfers
gt = gov_transfers.load_pandas().data

# Limit to the bandwidth ourselves
gt = gt.query('abs(Income_Centered) < .02')

# Estimate the discontinuity
rdd = rddensity(gt['Income_Centered'], c = 0)
print(repr(rdd))
