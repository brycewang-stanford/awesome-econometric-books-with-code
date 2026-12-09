* Thompson, Bayesian Analysis with Stata, Chapter 3 (ch03.do).
clear all
do bas_setup.do
parity_open ch03

use "$bas/polyp.dta", clear
drop if f == 0
expand f
quietly summarize y
local a = 3 + r(sum)
local s = 1/(1/0.3 + r(N))
pnum sec3_2_conj mean `a'*`s' sd sqrt(`a')*`s' q025 invgammap(`a',0.025)*`s' q975 invgammap(`a',0.975)*`s'

poisson y
pex sec3_3_mle

bayes, prior({y:_cons}, normal(0,100)) rseed(3340) mcmcsize(20000) burnin(5000): poisson y
pmcmc sec3_4_bayes

nbreg y
pex sec3_8_nbreg

* Section 3.8: zero-truncated generalized Poisson for the women, the book's
* log posterior as an llf() expression, gamma priors (shape, scale)
use "$bas/polyp.dta", clear
keep if gender == "Female" & f > 0
bayesmh y [fw=f], likelihood(llf(y*log({mu}/(1+{alpha}*{mu})) + (y-1)*log(1+{alpha}*y) ///
    - {mu}/(1+{alpha}*{mu})*(1+{alpha}*y) - log(1-exp(-{mu}/(1+{alpha}*{mu}))))) ///
    prior({mu}, gamma(3, 0.3)) prior({alpha}, gamma(0.5, 2)) ///
    initial({mu} 1 {alpha} 0.1) rseed(2789102) mcmcsize(100000) burnin(5000)
pmcmc sec3_8_gp_bayes

parity_close
