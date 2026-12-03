* Mitchell (2021), Chapter 11 -- polynomial by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch11
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

regress realrinc i.female##c.age##c.age educ
pex sec11_2_ols
testparm i.female#c.age i.female#c.age#c.age
ptest sec11_2_test
margins, at(female=(0 1) age=(20(10)70))
pmg sec11_2_margins
margins, dydx(age) at(female=(0 1) age=(20(10)70))
pmg sec11_2_slopes
margins, dydx(female) at(age=(20(10)70))
pmg sec11_2_gap
nlcom -_b[age]/(2*_b[c.age#c.age])
pmg sec11_2_peak_men
nlcom -(_b[age]+_b[1.female#c.age])/(2*(_b[c.age#c.age]+_b[1.female#c.age#c.age]))
pmg sec11_2_peak_women

parity_close
