* Mitchell (2021), Chapter 10 -- linear by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch10
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

* 10.2
regress realrinc i.female##c.educ age
pex sec10_2_ols
margins female, dydx(educ)
pmg sec10_2_slopes
margins, dydx(female) at(educ=(8 12 16 20))
pmg sec10_2_gap
margins, at(female=(0 1) educ=(8 12 16 20))
pmg sec10_2_margins

* 10.3
regress realrinc i.race##c.educ age i.female
pex sec10_3_ols
margins race, dydx(educ)
pmg sec10_3_slopes
margins race, dydx(educ) pwcompare(effects)
pvs sec10_3_slope_pw
testparm i.race#c.educ
ptest sec10_3_test
plcs sec10_3_gaps "2.race + 8*2.race#c.educ" "3.race + 8*3.race#c.educ" "2.race + 16*2.race#c.educ" "3.race + 16*3.race#c.educ"

parity_close
