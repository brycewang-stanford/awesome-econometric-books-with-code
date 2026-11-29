* Hansen, Econometrics, Chapter 3: the algebra of least squares -- Stata
* reference run of chapter3.do.
clear all
do hansen_setup.do
parity_open ch03

use "$h/cps09mar", clear
gen wage = ln(earnings/(hours*week))
gen experience = age - education - 6
gen exp2 = (experience^2)/100
gen mbf = (race == 2) & (marital <= 2) & (female == 1)
gen mbf12 = (mbf == 1) & (experience == 12)
gen sam = (race == 4) & (marital == 7) & (female == 0)

reg wage education if mbf12 == 1
pex sec3_7_mbf12
reg wage education experience exp2 if sam == 1
pex sec3_7_sam

predict double leverage, hat
predict double e, residual
gen double d = e*leverage/(1-leverage)
psum sec3_21_influence d if sam == 1
summarize leverage if sam == 1
psc sec3_21_maxlev r(max)

reg wage education experience exp2 if sam == 1 & experience < 51
pex sec3_22_restricted
predict double leverage1, hat
predict double e1, residual
gen double d1 = e1*leverage1/(1-leverage1)
psum sec3_22_influence d1 if sam == 1 & experience < 51

parity_close
