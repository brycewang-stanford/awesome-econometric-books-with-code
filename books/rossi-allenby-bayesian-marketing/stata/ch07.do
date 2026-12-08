* Bayesian Statistics and Marketing, Chapter 7 (rivGibbs on tuna) -- Stata
* reference run. Run python bsm_data.py and python ch07_simultaneity.py first
* (CSV copies, the stacked tuna data and the simulated data).
clear all
do bsm_setup.do
parity_open ch07

* 7.1 quantiles of sales of brands 1-4 (type 7)
import delimited using "$csv/tuna.csv", clear asdouble case(preserve)
pq7 ex7_1_q MOVE1 MOVE2 MOVE3 MOVE4

* 7.2 the stacked data (built in Python from tuna.csv): OLS and 2SLS anchors
import delimited using "$csv/tuna_stack.csv", clear asdouble case(preserve)
regress y lprice b1 b2 b3
pex ex7_2_ols
ivregress 2sls y b1 b2 b3 (lprice = lwhprice), small
pex ex7_2

* 7.3 rivGibbs: the joint normal model of both equations. bayesm's priors:
* N(0, 100 I) on both coefficient vectors, Sigma ~ IW(5, 5 I).
matrix S = 5 * I(2)
bayesmh (y lprice b1 b2 b3) (lprice lwhprice b1 b2 b3),           ///
    likelihood(mvnormal({Sigma,m}))                                ///
    prior({y:} {lprice:}, normal(0, 100))                          ///
    prior({Sigma,m}, iwishart(2, 5, S))                            ///
    block({y:}) block({lprice:}) block({Sigma,m}, gibbs)           ///
    mcmcsize(20000) burnin(5000) rseed(66) dots(0)
pmcmc ex7_3, params({y:} (sigma2_y: {Sigma_1_1}) (sigma2_d: {Sigma_2_2}) ///
    (corr: {Sigma_2_1}/sqrt({Sigma_1_1}*{Sigma_2_2})) {lprice:})

* 7.4 the simulated example of rivGibbs.Rd (data drawn in Python)
import delimited using "$csv/sim_ch07.csv", clear asdouble case(preserve)
bayesmh (y x) (x z), likelihood(mvnormal({Sigma,m}))              ///
    prior({y:} {x:}, normal(0, 100))                               ///
    prior({Sigma,m}, iwishart(2, 5, S))                            ///
    block({y:}) block({x:}) block({Sigma,m}, gibbs)                ///
    mcmcsize(20000) burnin(5000) rseed(66) dots(0)
pmcmc ex7_4, params({y:} (sigma2_y: {Sigma_1_1}) (sigma2_d: {Sigma_2_2}) ///
    (corr: {Sigma_2_1}/sqrt({Sigma_1_1}*{Sigma_2_2})) {x:})
parity_close
