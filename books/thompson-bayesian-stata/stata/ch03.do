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

parity_close
