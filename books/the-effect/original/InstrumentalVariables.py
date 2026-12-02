# ---- 19.2.1 Instrumental Variables EstimatorsCopy link
import pandas as pd
from linearmodels.iv import IV2SLS
from causaldata import social_insure
d = social_insure.load_pandas().data

# Add a [endogenous ~ instrument] segment to the formula
m = IV2SLS.from_formula('''takeup_survey ~ 
male + age + agpop + ricearea_2010 + literacy + 
intensive + risk_averse + disaster_prob + C(village) + 
[pre_takeup_rate ~ default]''', data = d)

# since we want to cluster, and will use
# m.notnull to see which observations to drop
second_stage = m.fit(cov_type = 'clustered', 
clusters = d['address'][m.notnull])

# If we want the first stage we must do it ourselves!
# move the endogenous variable to the dependent position
# and make the instrument a predictor, removing the []
first_stage = IV2SLS.from_formula('''pre_takeup_rate ~ 
male + age + agpop + ricearea_2010 + literacy + 
intensive + risk_averse + disaster_prob + C(village) + 
default''', data = d).fit(cov_type = 'clustered', 
clusters = d['address'][m.notnull])

first_stage
second_stage
