* Thompson, Bayesian Analysis with Stata, Chapter 4 (ch04.do).
clear all
do bas_setup.do
parity_open ch04

use "$bas/shoulder.dta", clear
gen double y = log(pain/(10-pain))
gen double x = age - 55
regress y age
pex sec4_2_ols

bayes, prior({y:_cons}, normal(0,100)) prior({y:x}, normal(0,0.01)) prior({sigma2}, igamma(4,4)) ///
    rseed(569014) mcmcsize(20000) burnin(5000): regress y x
pmcmc sec4_2_gibbs

qreg y x
pex sec4_6_lad

* bayesmh's own log-likelihood: the linear predictor written out (no indepvars allowed)
bayesmh y, noconstant likelihood(llf(ln(0.25) - ln({sig}) - 0.5*abs(y - {xb:_cons} - {xb:x}*x)/{sig})) ///
    prior({xb:_cons}, normal(0,100)) prior({xb:x}, normal(0,0.01)) prior({sig}, igamma(1,1)) ///
    initial({sig} 1) rseed(4606) mcmcsize(20000) burnin(5000)
pmcmc sec4_6_laplace

parity_close
