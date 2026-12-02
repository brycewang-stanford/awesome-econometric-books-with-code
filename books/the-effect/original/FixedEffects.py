# ---- 16.2.1 Regression EstimatorsCopy link
import numpy as np
import statsmodels.formula.api as smf
from causaldata import gapminder
gm = gapminder.load_pandas().data

# Put GDP per capita in log format since it's very skewed
gm['logGDPpercap'] = np.log(gm['gdpPercap'])

# Use groupby to perform calculations by group
# Then use transform to subtract each variable's 
# within-group mean to get within variation
gm[['logGDPpercap_within','lifeExp_within']] = (gm.
groupby('country')[['logGDPpercap','lifeExp']].
transform(lambda x: x - np.mean(x)))

# Analyze the within variation
m1 = smf.ols(formula = 'lifeExp_within ~ logGDPpercap_within', 
data = gm).fit()
m1.summary()

# ---- 16.2.1 Regression EstimatorsCopy link
import numpy as np
import statsmodels.formula.api as smf
from causaldata import gapminder
gm = gapminder.load_pandas().data
gm['logGDPpercap'] = np.log(gm['gdpPercap'])

# Use C() to include binary variables for a categorical variable
m2 = smf.ols(formula = '''lifeExp ~ logGDPpercap + 
C(country)''', data = gm).fit()
m2.summary()

# ---- 16.2.2 Multiple Sets of Fixed EffectsCopy link
import linearmodels as lm
from causaldata import gapminder
gm = gapminder.load_pandas().data
gm['logGDPpercap'] = np.log(gm['gdpPercap'])

# Set our individual and time (index) for our data
gm = gm.set_index(['country','year'])

# Specify the regression model
# And estimate with both sets of fixed effects
# EntityEffects and TimeEffects
# (this function can't handle more than two)
mod = lm.PanelOLS.from_formula(
'''lifeExp ~ logGDPpercap + 
             EntityEffects + 
             TimeEffects''',gm)

twfe = mod.fit()
print(twfe)

# ---- 16.3.1 Clustered Standard ErrorsCopy link
import pandas as pd
import linearmodels as lm
from causaldata import gapminder
gm = gapminder.load_pandas().data
gm['logGDPpercap'] = np.log(gm['gdpPercap'])

# Set our individual and time (index) for our data
gm = gm.set_index(['country','year'])

mod = lm.PanelOLS.from_formula(
'''lifeExp ~ logGDPpercap + 
              EntityEffects''',gm)

# Specify clustering when we fit the model
clfe = mod.fit(cov_type = 'clustered',
               cluster_entity = True)
print(clfe)
