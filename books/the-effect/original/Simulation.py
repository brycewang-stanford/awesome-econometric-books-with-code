# ---- 15.2 Alas, We Must CodeCopy link
import pandas as pd
import numpy as np

# Create a reusable generator. 
# If we want the results to be the same every time, set a seed
rng = np.random.default_rng(1000)

# Create a DataFrame with pd.DataFrame. The size argument of the random 
# functions gives us the number of observations
d = pd.DataFrame({
    # normal data is by default mean 0, sd 1
    'eps': rng.normal(size = 200),
    # Uniform data is by default from 0 to 1
    'Y': rng.uniform(size = 200),
    # We can use binomial to make binary data
    # with unequal probabilities
    'X': rng.binomial(1, .2, size = 200)
})

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np

# If we want the results to be the same every time, set a seed
rng = np.random.default_rng(1000)

# Create a DataFrame with pd.DataFrame. The size argument of the random 
# functions gives us the number of observations
d = pd.DataFrame({
    # Have W go from 0 to .1
    'W': rng.uniform(0, .1, size = 200)})

# Higher W makes X = 1 more likely
d['X'] = rng.uniform(size = 200) < .2 + d['W']

# The true effect of X on Y is 3
d['Y'] = 3*d['X'] + d['W'] + rng.normal(size = 200)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np

# Make sure to create the generator OUTSIDE the function. 
# We want DIFFERENT results each time we run the function.
# (but the same set of different results, thus the seed)
rng = np.random.default_rng(1000)

# Make a function with def. The "N = 200" argument gives it an argument N
# that we'll use for sample size. The "=200" sets the default to 200
def create_data(N = 200):
    d = pd.DataFrame({
     'W': rng.uniform(0, .1, size = N)})
    d['X'] = rng.uniform(size = N) < .2 + d['W']
    d['Y'] = 3*d['X'] + d['W'] + rng.normal(size = N)
    # Use return() to send our created data back
    return(d)

# And run our function!
create_data(500)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np
from itertools import product
rng = np.random.default_rng(1000)

# N for number of individuals, T for time periods
def create_panel_data(N = 200, T = 10):
    # Use product() to get all combinations of individual and
    # time (if you want some to be incomplete, drop later)
    p = pd.DataFrame(
    product(range(0,N), range(0, T)))
    p.columns = ['ID','t']
    
    # Individual- and time-varying variable
    p['W1'] = rng.normal(size = N*T)
    
    # Individual data
    indiv_data = pd.DataFrame({
        'ID': range(0,N),
        'W2': rng.normal(size = N)})
    
    # Bring them together
    p = pd.merge(p, indiv_data, on = 'ID')
    
    # Create X, caused by W1 and W2
    p['X'] = 2*p['W1'] + 1.5*p['W2'] + rng.normal(size = N*T)
    
    # And create Y. The true effect of X on Y is 3
    # But W1 and W2 have causal effects too
    p['Y'] = 3*p['X'] + p['W1']- 2*p['W2'] + rng.normal(size = N*T)
    return(p)

create_panel_data(100, 5)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np
rng = np.random.default_rng(1000)

def create_het_data(N = 200):
    d = pd.DataFrame({
        'X': rng.uniform(size = N)})
    # Let the standard deviation of the error
    # Be related to X. Heteroskedasticity!
    d['Y'] = 3*d['X'] + rng.normal(scale = 5*d['X'])
    
    return(d)

create_het_data(500)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np
from itertools import product
rng = np.random.default_rng(1000)

# N for number of individuals, T for time periods
def create_clus_data(N = 200, T = 10):
    # We're going to create errors clustered at the 
    # ID level. So we can follow our steps from making panel data
    p = pd.DataFrame(
    product(range(0,N), range(0, T)))
    p.columns = ['ID','t']
    
    # Individual- and time-varying variable
    p['W'] = rng.normal(size = N*T)
    
    # Now an individual-specific error cluster
    indiv_data = pd.DataFrame({
        'ID': range(0,N),
        'C': rng.normal(size = N)})
    
    # Bring them together
    p = pd.merge(p, indiv_data, on = 'ID')
    
    # Create X
    p['X'] = 2*p['W'] + rng.normal(size = N*T)
    
    # And create Y. The error term has two components: the individual
    # cluster C, and the  individual-and-time-varying element
    p['Y'] = 3*p['X'] + (p['C'] + rng.normal(size = N*T))
    return(p)

create_clus_data(100, 5)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np
from itertools import product
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

def est_model(N = 200, T = 10):
    # This uses create_clus_data from earlier
    d = create_clus_data(N, T)
    
    # Run a model that should be unbiased
    # if clustered errors themselves don't bias us!
    m  = smf.ols('Y ~ X + W', data = d).fit()
    
    # Get the coefficient on X, which SHOULD be true value 3 on average
    x_coef = m.params['X']
    return(x_coef)

# Estimate our model!
est_model(200, 5)

# ---- 15.2.1 Creating DataCopy link
import pandas as pd
import numpy as np
from itertools import product
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

# This runs est_model once for each iteration as it iterates through 
# the range from 0 to 999 (1000 times total)
estimates = [est_model(200, 5) for i in range(0,1000)]

# ---- 15.3.1 Trying out New EstimatorsCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

# Data creation function. Let's also make the function more 
# flexible - we can choose our own true effect!
def create_data(N, true):
    d = pd.DataFrame({'X': rng.normal(size = N)})
    d['Y'] = true*d['X'] + rng.normal(size = N)
    return(d)
    
# Estimation function. keep is the portion of data in each tail 
# to keep. So .2 would keep the bottom and top 20% of X
def est_model(N, keep, true):
    d = create_data(N, true)
    
    # Agus' estimator!
    d = d.loc[(d['X'] <= np.quantile(d['X'], keep)) | 
    (d['X'] >= np.quantile(d['X'], 1-keep))]
    m = smf.ols('Y~X', data = d).fit()
    
    # Return the two things we want as an array
    ret = [m.params['X'], m.bse['X']]
    return(ret)

# Estimate the results 1000 times
results = [est_model(1000, .2, 2) for i in range(0,1000)]

# Turn into a DataFrame
results = pd.DataFrame(results, columns = ['coef', 'se'])
# Let's see what we got!
(np.mean(results['coef']), np.std(results['coef']),
np.mean(results['se']))

# ---- 15.3.2 Comparing EstimatorsCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

def est_model(N, keep, true):
    d = create_data(N, true)
    
    # Regular estimator
    m1 = smf.ols('Y~X', data = d).fit()
    
    # Agus' estimator!
    d = d.loc[(d['X'] <= np.quantile(d['X'], keep)) | 
    (d['X'] >= np.quantile(d['X'], 1-keep))]
    
    m2 = smf.ols('Y~X', data = d).fit()
    
    # Return the two things we want as an array
    ret = [m1.params['X'], m2.params['X']]
    
    return(ret)

# Estimate the results 1000 times
results = [est_model(1000, .2, 2) for i in range(0,1000)]

# Turn into a DataFrame
results = pd.DataFrame(results, columns = ['coef_reg', 'coef_agus'])
# Let's see what we got!
results.describe()

# ---- 15.3.3 Breaking ThingsCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

# Have settings for strength of W -> X and for W -> Y
# These are relative to the standard deviation
# of the random components of X and Y, which are 1 each
# (np.random.normal() defaults to a standard deviation of 1)
def create_data(N, effectWX, effectWY):
    d = pd.DataFrame({'W': rng.normal(size = N)})
    d['X'] = effectWX*d['W'] + rng.normal(size = N)
    # True effect is 5
    d['Y'] = 5*d['X'] + effectWY*d['W'] + rng.normal(size = N)
    return(d)

# Our estimation function
def est_model(N, effectWX, effectWY):
    d = create_data(N, effectWX, effectWY)

    # Biased estimator - no W control!
    # But how bad is it?
    m = smf.ols('Y~X', data = d).fit()
    return(m.params['X'])


# Iteration function! Option iters determines number of iterations
def iterate(N, effectWX, effectWY, iters):
    results = [est_model(N, effectWX, effectWY) for i in range(0,iters)]
    
    # We want to know *how biased* it is, so compare to true-effect 5
    return(np.mean(results) - 5)

# Now try different settings to see how bias changes!
# Here we'll use a small number of iterations (200) to 
# speed things up, but in general bigger is better

# Should be unbiased
iterate(2000, 0, 0, 200) 
# Should still be unbiased
iterate(2000, 0, 1, 200) 
# How much bias? 
iterate(2000, 1, 1, 200) 
# Now?
iterate(2000, .1, .1, 200) 
# Does it make a difference whether the effect
# is stronger on X or Y?
iterate(2000, .5, .1, 200)
iterate(2000, .1, .5, 200)

# ---- 15.4.4 Coding a Power Analysis SimulationCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
rng = np.random.default_rng(1000)

# Follow the description in the text for data creation. Since we want to 
# get minimum sample size and minimum detectable effect, allow both sample 
# size and effect to vary.
# diff is the difference in effects between boys and girls
def create_data(N, effect, diff):
    d = pd.DataFrame({'W': rng.normal(size = N),
                       'girl': rng.choice(2, size = N)})
    # A one-SD change in W makes treatment 10% less likely
    d['Training'] = rng.uniform(size = N) + .1*d['W'] < .5
    d['Test'] = effect*d['Training'] + diff*d['girl']*d['Training']
    d['Test'] = d['Test'] + 4*d['W'] + rng.normal(scale = 9, size = N)
    return(d)

# Our estimation function
def est_model(N, effect, diff):
    d = create_data(N, effect, diff)
    
    # Our model
    m = smf.ols('Test~girl*Training + W', data = d).fit()
    
    # By looking we can spot that the name of the 
    # interaction term is girl:Training[T.True]
    sig = m.pvalues['girl:Training[T.True]'] < .05
    return(sig)

# Iteration function!
def iterate(N, effect, diff, iters):
    results = [est_model(N, effect, diff) for i in range(0,iters)]

    # We want to know statistical power, 
    # i.e., the proportion of significant results
    return(np.mean(results))

# Let's find the minimum sample size
mss = [[N, iterate(N, 2, .8, 500)] for 
N in [10000, 15000, 20000, 25000]]
# Look for the first N with power above 90%
pd.DataFrame(mss, columns = ['N','Power'])

# Now for the minimum detectable effect
mde = [[diff, iterate(2000, 2, diff, 500)] for 
diff in [.8, 1.6, 2.4, 3.2]]
pd.DataFrame(mde, columns = ['Effect', 'Power'])

# ---- 15.5.1 Coding a BootstrapCopy link
import pandas as pd
import numpy as np
import seaborn as sns
rng = np.random.default_rng(1000)
# Get our data to bootstrap
iris = sns.load_dataset('iris')

def create_boot(d):
    N = d.shape[0]
    index = rng.choice(N, size = N)
    d = d.iloc[index]
    return(d)

# Create a bootstrap sample
create_boot(iris)

# ---- 15.5.1 Coding a BootstrapCopy link
import pandas as pd
import numpy as np
from resample.bootstrap import bootstrap
import statsmodels.formula.api as smf
import seaborn as sns
rng = np.random.default_rng(1000)
# Get our data to bootstrap
iris = sns.load_dataset('iris')

# Estimation - the first argument should be for the bootstrapped data
def est_model(d):
    # bootstrap() makes an array, not a DataFrame
    d = pd.DataFrame(d)
    # Oh also it tossed out the column names
    d.columns = ['sepal_length','sepal_width','petal_length']
    m = smf.ols(formula = 'sepal_length ~ sepal_width + petal_length',
    data = d).fit()
    coefs = [m.params['sepal_width'], m.params['petal_length']]
    return(coefs)

# Bootstrap the iris data, estimate with est_model, and do it 1000 times
# We toss out the string variable; this tends to confuse bootstrap
b = bootstrap(sample = iris[['sepal_length','sepal_width','petal_length']], 
              fn = est_model, size = 1000)

# Get our standard errors
bDF = pd.DataFrame(b, columns = ['SW','PL'])
bDF.std()

# ---- 15.5.2 Bootstrap VariantsCopy link
import pandas as pd
import numpy as np
rng = np.random.default_rng(1000)

# Example data
d = pd.DataFrame({'ID': [1,1,2,2,3,3],
                  'X': [1,2,3,4,5,6]})
# Now, get our data frame just of IDs
IDs = pd.DataFrame({'ID': np.unique(d['ID'])})

# Our bootstrap resampling function
def create_boot(d, IDs):
    # Resample our ID data
    N = IDs.shape[0]
    index = rng.choice(N, size = N)
    bs_ID = IDs.iloc[index]
    
    # And our full data
    bs_d = d.merge(bs_ID, how = 'inner', on = 'ID')
    return(bs_d)

# Create a cluster bootstrap data set
create_boot(d, IDs)
