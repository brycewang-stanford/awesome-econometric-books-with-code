* Mitchell (2021), Chapter 5 -- continuous by continuous interactions.
clear all
do ivrm_setup.do
parity_open ch05
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

* 5.2 linear by linear
regress realrinc c.age##c.educ i.female
pex sec5_2_ols
margins, at(educ=(8 12 16 20) age=(30(10)70))
pmg sec5_2_margins
margins, dydx(age) at(educ=(8 12 16 20))
pmg sec5_2_age_slopes
margins, dydx(educ) at(age=(30(10)70))
pmg sec5_2_educ_slopes

* 5.3 linear by quadratic
regress realrinc c.educ##c.age##c.age i.female
pex sec5_3_ols
testparm c.educ#c.age c.educ#c.age#c.age
ptest sec5_3_test
margins, at(educ=(8 12 16 20) age=(30(10)70))
pmg sec5_3_margins
margins, dydx(educ) at(age=(30(10)70))
pmg sec5_3_educ_slopes
margins, dydx(age) at(educ=(8 12 16 20) age=(30(10)70))
pmg sec5_3_age_slopes

parity_close
