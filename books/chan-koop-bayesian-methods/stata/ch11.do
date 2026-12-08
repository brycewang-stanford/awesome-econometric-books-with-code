* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 11 (ch11.do).
clear all
do ck_setup.do
parity_open ch11

* 11.3 natural conjugate posterior, b0 = (0, 1), V0 = I, nu0 = 1, s02 = 1
ckload ch2q2
gen double one = 1
matrix b0 = (1 \ 0)
matrix V0 = I(2)
pconj ex11_3 y x one, b0(b0) vv0(V0) nu0(1) s02(1) names(x _cons)

parity_close
