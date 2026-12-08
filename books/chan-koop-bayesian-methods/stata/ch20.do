* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 20 (ch20.do).
clear all
do ck_setup.do
parity_open ch20

* 20.1 VAR(2) for inflation, unemployment and the federal funds rate, OLS (the sample of VAR.m: observations 5 on, lags from 3 and 4)
ckload macro
tsset t
var inflation unrate fedfunds if t >= 5, lags(1/2)
pall ex20_1_ols

parity_close
