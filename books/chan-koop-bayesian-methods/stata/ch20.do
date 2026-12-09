* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 20 (ch20.do).
clear all
do ck_setup.do
parity_open ch20

* 20.1 VAR(2) for inflation, unemployment and the federal funds rate, OLS (the sample of VAR.m: observations 5 on, lags from 3 and 4)
ckload macro
tsset t
var inflation unrate fedfunds if t >= 5, lags(1/2)
pall ex20_1_ols

* 20.1 the same VAR(2) under the independent Normal-Wishart prior (VAR.m):
* coefficients N(0, 1), intercepts N(0, 10), Sigma ~ IW(6, I)
matrix C = I(21)
foreach j in 7 14 21 {
    matrix C[`j', `j'] = 10
}
matrix S = I(3)
bayes, minniwishprior(mean(0,0,0) cov(C) df(6) scale(S)) mcmcsize(20000) burnin(1000) rseed(201) : ///
    var inflation unrate fedfunds if t >= 5, lags(1/2)
pmcmc ex20_1_nw

* 20.2 Minnesota BVAR(1) with a fixed (AR) error covariance, prior mean 0 (bvar_minnesota.m)
bayes, minnfixedcovprior(mean(0,0,0) selftight(`=sqrt(.5)') crosstight(`=sqrt(.5)') lagdecay(1) ///
    exogtight(`=10/sqrt(.5)')) mcmcsize(10000) rseed(202) : var inflation unrate fedfunds, lags(1)
pmcmc ex20_2

parity_close
