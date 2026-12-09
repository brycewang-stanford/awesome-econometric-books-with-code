* Regression and Other Stories, Chapter 22 -- Stata reference run.
do ros_setup.do
parity_open ch22
rosuse golf
glm y x, family(binomial n)
pex sec22_2_golf_grouped
* geometry-based model (golf_trig.stan): ML estimate of the angle error sigma
scalar rr = (1.68/2)/12
scalar RR = (4.25/2)/12
mlexp (lnfactorial(n) - lnfactorial(y) - lnfactorial(n-y) ///
    + y*ln(2*normal(asin((RR-rr)/x)/{sigma=.02}) - 1) ///
    + (n-y)*ln(2 - 2*normal(asin((RR-rr)/x)/{sigma})))
* exported as sigma_angle (mlexp stores it as sigma:_cons)
file write pfile "sec22_3_golf_trig,sigma_angle," %21.0g (_b[sigma:_cons]) "," %21.0g (_se[sigma:_cons]) _n
file write pfile "sec22_3_golf_trig,_N," %21.0g (e(N)) "," _n
generate long miss = n - y
expand 2, generate(dup)
generate byte made = dup == 0
generate long w = cond(made, y, miss)
drop if w == 0
expand w
logit made x
pex sec22_1_golf_logit
parity_close
