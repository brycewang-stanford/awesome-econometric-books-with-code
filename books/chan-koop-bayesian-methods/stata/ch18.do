* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 18 (ch18.do).
clear all
do ck_setup.do
parity_open ch18

* 18.1 local level model for US PCE inflation, ML
ckload uspce
tsset t
ucm y, model(llevel)
psc ex18_1_mle_var_obs _b[/var(y)]
psc ex18_1_mle_var_level _b[/var(level)]

* 18.5 two-state Markov-switching mean for US GDP growth, ML
ckload usgdp
tsset t
mswitch dr y, states(2)
pall ex18_5_mle

parity_close
