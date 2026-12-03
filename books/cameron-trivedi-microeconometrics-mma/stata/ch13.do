* Cameron and Trivedi, Chapter 13.2.2 -- Bayes' theorem for a normal mean
* with a normal prior (mma13p1bayesthm.do).
clear all
do mma_setup.do
parity_open ch13
local nobs 50
local ybar 10
local sigmasq 100
local mu 5
local tausq 3
local tau1sq = 1/((`nobs'/`sigmasq') + (1/`tausq'))
local mu1 = `tau1sq'*((`ybar'*`nobs'/`sigmasq') + (`mu'/`tausq'))
pnum sec13_2_posterior mean `mu1' var `tau1sq'
clear
set obs 150
gen xeval = 0.1*_n
gen likelihood = normalden(xeval, `ybar', sqrt(`sigmasq'/`nobs'))
gen prior = normalden(xeval, `mu', sqrt(`tausq'))
gen posterior = normalden(xeval, `mu1', sqrt(`tau1sq'))
foreach v in likelihood prior posterior {
    quietly summarize `v'
    pnum sec13_2_curve_`v' sum r(sum) max r(max) at50 `v'[50] at80 `v'[80]
}
parity_close
