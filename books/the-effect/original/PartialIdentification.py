# ---- 21.2.2 Resolving Back Doors with Partial Identification in RegressionCopy link
import pandas as pd
import statsmodels.formula.api as smf
import sensemakr as smkr

from causaldata import ccdrug
cc = ccdrug.load_pandas().data

# The full set of covariates, everything but intercept and treatment
all_covs = list(cc.columns[1:])
# Regress on male and all covariates
m = smf.ols('custody ~ male + ' + ' + '.join(list(cc.columns[1:])), 
    data=cc).fit()
# Get covariate names again, this time accounting for factor names
covs = list(m.params.index)
covs.remove('male')
covs.remove('Intercept')


bounds = smkr.Sensemakr(m,treatment = "male",
                              benchmark_covariates={
                          'All Covariates': covs,
                          'Culpability': covs[15:17],
                          'Drug Class': covs[10:15]})
# Make a graph, with a big range for the "All Covariates" adjustment
bounds.plot(treatment = 'male', lim = .3, lim_y = 1)
# Find the robustness value from the graph
bounds.sensitivity_stats['rv_q']

# Extreme-case analysis
bounds.plot('extreme', treatment = 'male')
