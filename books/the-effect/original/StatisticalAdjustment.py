# ---- 13.1.7 Coding Up a RegressionCopy link
import pandas as pd
import statsmodels.formula.api as smf
from stargazer.stargazer import Stargazer
from causaldata import restaurant_inspections

res = restaurant_inspections.load_pandas().data

# Perform the first, one-predictor regression
# use the sm.ols() function, with ~ telling us what 
# the dependent variable varies over
m1 = smf.ols(formula = 'inspection_score ~ NumberofLocations', 
data = res).fit()

# Now add year as a control
# Just use + to add more terms to the regression
m2 = smf.ols(formula = 'inspection_score ~ NumberofLocations + Year', 
data = res).fit()

# Open a file to write to
f = open('regression_table.html', 'w')
# Give Stargazer a list of the models we want
# in our table and save to file
regtable = Stargazer([m1, m2])
f.write(regtable.render_html())
f.close()

# ---- 13.2.5 Coding Up Polynomials and InteractionsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# Use I() to insert calculations of your variables
# and ** to square
m1 = smf.ols(formula = '''inspection_score ~ 
  NumberofLocations + I(NumberofLocations**2) + 
  Year''', data = df).fit()
m1.summary()

# Use t_test to test linear combinations of coefficients
# be sure to test them against 0 to get the appropriate result
# coef is the estimate here, std err the SE.
# We know this is the right equation to use because we know
# the derivative - we need to figure that out first
m1.t_test('NumberofLocations + 2*I(NumberofLocations ** 2)*100 = 0')

# ---- 13.2.5 Coding Up Polynomials and InteractionsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# Use * to include two variables independently
# plus their interaction
# (: is interaction-only, we rarely use it)
m1 = smf.ols(formula = '''inspection_score ~ 
            NumberofLocations*Weekend + 
            Year''', data = df).fit()
m1.summary()

# Use t_test to test linear combinations of coefficients
# be sure to test them against 0 to get the appropriate result
# coef is the estimate here, std err the SE.
# We got the proper coefficient names from reading the reg table
m1.t_test('NumberofLocations + NumberofLocations:Weekend[T.True] = 0')

# ---- 13.2.6 Nonlinear RegressionCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# smf.logit wants the dependent variable to be numeric
df['Weekend'] = 1*df['Weekend']

# Use smf.logit to run logit
m1 = smf.logit(formula = "Weekend ~ Year", data = df).fit()
m1.summary()
# And get marginal effects
m1.get_margeff().summary()

# ---- 13.3.2 Fixing Your Standard ErrorsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# We can simply add cov_type = 'HC3' to our fit!
m1 = smf.ols(formula = 'inspection_score ~ Year + Weekend',
            data = df).fit(cov_type = 'HC3')

m1.summary()

# ---- 13.3.2 Fixing Your Standard ErrorsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# Get our data into a single time series!
df = df.groupby('Year').agg({'inspection_score': 'mean',
'Weekend':'mean'})
# Only use the years without a gap
df = df.query('Year <= 2009')

# We can simply add cov_type = 'HAC' to our fit, with maxlags specified
m1 = smf.ols(formula = 'inspection_score ~ Weekend',
            data = df).fit(cov_type = 'HAC', 
            cov_kwds={'maxlags':1})
m1.summary()
# Note that Python uses a "classic" form of HAC that does not apply 
# "pre-whiting", so results are often different from other languages

# ---- 13.3.2 Fixing Your Standard ErrorsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# We can simply add cov_type = 'cluster' to our fit, and specify the groups
m1 = smf.ols(formula = 'inspection_score ~ Year',
            data = df).fit(cov_type = 'cluster',
            cov_kwds={'groups': df['Weekend']})

m1.summary()

# ---- 13.3.2 Fixing Your Standard ErrorsCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# There are bootstrap estimators in Python but generally not designed for OLS
# So we'll make our own. Also see the Simulation chapter.
def our_reg(DF):
    # Resample with replacement
    resampler = np.random.randint(0,len(df),len(df))
    DF = DF.iloc[resampler]

    # Run our estimate
    m = smf.ols(formula = 'inspection_score ~ Year',
               data = DF).fit()
    # Get all coefficients
    return(dict(m.params))

# Run the function 2000 times and store results
results = pd.DataFrame([our_reg(df) for i in range(0,2000)])
# Mean and standard deviation are estimate and SE
results.describe()

# ---- 13.4.1 Sample WeightsCopy link
import statsmodels.formula.api as smf
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# Aggregate the data
df['Num_Inspections'] = 1
df = (df
.groupby('business_name')
.agg({'inspection_score': 'mean',
    'Year': 'min','Num_Inspections': 'sum'}))

# Here we call a special WLS function
m1 = smf.wls(formula = 'inspection_score ~ Year',
            weights = df['Num_Inspections'],
            data = df).fit()

# ---- 13.4.4 Penalized RegressionCopy link
import pandas as pd
import numpy as np
import statsmodels.formula.api as sm
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import PolynomialFeatures, StandardScaler
from sklearn.pipeline import Pipeline
from causaldata import restaurant_inspections
df = restaurant_inspections.load_pandas().data

# Create a matrix with predictors, interactions, and squares
X = df[['NumberofLocations','Year','Weekend']]
transform_pipeline = Pipeline(steps=[
    # Standardize the data
    ('scaler', StandardScaler()),
    # and add polynomials
    ('poly', PolynomialFeatures(2, interaction_only = False,
                           include_bias = False))])
X_all = transform_pipeline.fit_transform(X)

# Use LassoCV to pick a lambda with 20 chunks. 
reg = LassoCV(cv = 20, max_iter = 10000,
              ).fit(X_all,df['inspection_score'])

reg.coef_
# Looks like Weekend gets dropped. So we can redo OLS without it

m1 = smf.ols(formula = '''inspection_score ~ NumberofLocations + 
I(NumberofLocations**2) + Year + I(Year**2) + Weekend:Year +
NumberofLocations:Weekend + NumberofLocations:Year''', data = df).fit()
m1.summary()
