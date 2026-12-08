* Molak, Causal Inference and Discovery in Python, Chapter 7 (ch07.do).
clear all
do cd_setup.do
parity_open ch07

* 7.1 front-door two-stage regression
import delimited using "$sim/ch07_gps.csv", clear asdouble
regress z x
scalar bzx = _b[x]
regress y z x
pnum ex7_1 frontdoor bzx*_b[z]

* 7.2 backdoor regression; 7.3 DML with OLS learners on the saved folds
import delimited using "$sim/ch07_five.csv", clear asdouble
regress y x q
pex ex7_2
xfitols yhat y q
xfitols xhat x q
gen double ry = y - yhat
gen double rd = x - xhat
plrse ry rd
pest ex7_3 r(b) r(se)

* 7.4 GCM counterfactual under do(X = .21)
import delimited using "$sim/ch07_gcm.csv", clear asdouble
regress y s q x
scalar ycf = .75 + _b[x]*(.21 - .5)
regress p x y
pnum ex7_4 Y ycf P .34+_b[x]*(.21-.5)+_b[y]*(ycf-.75)

parity_close
