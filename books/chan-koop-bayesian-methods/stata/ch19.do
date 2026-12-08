* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 19 (ch19.do).
clear all
do ck_setup.do
parity_open ch19

* 19.4-19.5 ARCH(4) and GARCH(1,1) for NYSE returns, ML (Newton-Raphson, OIM s.e.)
ckload nyse
tsset t
arch y, arch(1/4) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
pall ex19_4_mle
arch y, arch(1) garch(1) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
pall ex19_5_mle

parity_close
