* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 15 (ch15.do).
clear all
do ck_setup.do
parity_open ch15

* 15.7 two-component normal mixture, ML
ckload schiz
fmm 2: regress t
matrix list e(b)
pall ex15_7_mle

* 15.11 quantile regression at p = .25
ckload acs
qreg y ed, quantile(.25)
pex ex15_11_qreg

parity_close
