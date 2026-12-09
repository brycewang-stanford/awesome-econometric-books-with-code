* Thompson, Bayesian Analysis with Stata, Chapter 9 (ch09.do).
clear all
do bas_setup.do
parity_open ch09

use "$bas/salm.dta", clear
gen x1 = log(x + 10)
gen x2 = x / 100
gen obs = _n
poisson y x1 x2
pex sec9_3_pois
mepoisson y x1 x2 || obs:
pex sec9_3_mepois
pnum sec9_3_var var_obs _b[/var(_cons[obs])] se_var_obs _se[/var(_cons[obs])]
bayes, prior({y:}, normal(0,1e6)) prior({U0:sigma2}, igamma(0.001,0.001)) ///
    rseed(9301) mcmcsize(50000) burnin(10000): mepoisson y x1 x2 || obs:
pmcmc sec9_3_bayes

parity_close
