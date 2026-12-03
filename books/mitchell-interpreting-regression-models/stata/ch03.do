* Mitchell (2021), Chapter 3 -- continuous predictors: polynomials.
clear all
do ivrm_setup.do
parity_open ch03
use "$iv/gss_ivrm", clear

* 3.2 quadratic
regress realrinc c.age##c.age educ i.female
pex sec3_2_quad
margins, at(age=(20(10)80))
pmg sec3_2_margins
margins, dydx(age) at(age=(20(10)80))
pmg sec3_2_slopes
nlcom -_b[age]/(2*_b[c.age#c.age])
pmg sec3_2_peak

* 3.3 cubic
regress realrinc c.age##c.age##c.age educ i.female
pex sec3_3_cubic
margins, at(age=(20(10)80))
pmg sec3_3_margins
margins, dydx(age) at(age=(20(10)80))
pmg sec3_3_slopes

* 3.4 fractional polynomial
fp <age>: regress realrinc <age> educ i.female
pex sec3_4_fp
matrix P = e(fp_fp)
pnum sec3_4_powers p1 P[1,1] p2 P[1,2] deviance -2*e(ll)

* 3.5 centred age
generate double age40 = age - 40
regress realrinc c.age40##c.age40 educ i.female
pex sec3_5_centered

parity_close
