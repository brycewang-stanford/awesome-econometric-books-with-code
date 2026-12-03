* Mitchell (2021), Chapter 18 -- nonlinear models.
clear all
do ivrm_setup.do
parity_open ch18
use "$iv/gss_ivrm", clear
preserve

* 18.2 logit
keep if !missing(vhappy, educ, age)
logit vhappy educ i.female age
pex sec18_2_logit
margins female
pmg sec18_2_female
margins, at(educ=(8 12 16 20))
pmg sec18_2_margins
margins, dydx(educ)
pmg sec18_2_ame
margins, dydx(educ) at(educ=(8 12 16 20))
pmg sec18_2_slopes
restore, preserve
keep if !missing(smoke, educ, age)
logit smoke i.female##c.educ age
pex sec18_2_smoke
margins female, dydx(educ)
pmg sec18_2_smoke_slopes
margins, dydx(female) at(educ=(8 12 16 20))
pmg sec18_2_smoke_gap

* 18.3 mlogit
restore, preserve
keep if !missing(haprate, educ, age)
mlogit haprate educ i.female age, base(2)
* the equations are named by the value labels of haprate
local e1 : word 1 of `e(eqnames)'
local e3 : word 3 of `e(eqnames)'
pex sec18_3_eq1, eq(`e1')
pex sec18_3_eq3, eq(`e3')
margins, at(educ=(8 12 16 20)) predict(outcome(1))
pmg sec18_3_pr1
margins, at(educ=(8 12 16 20)) predict(outcome(3))
pmg sec18_3_pr3
margins, dydx(educ)
pmg sec18_3_ame

* 18.4 ologit
restore, preserve
keep if !missing(health, educ, age)
ologit health educ i.female age
pex sec18_4_ologit
plcs sec18_4_cuts "_b[/cut1]" "_b[/cut2]" "_b[/cut3]"
margins, at(educ=(8 12 16 20)) predict(outcome(4))
pmg sec18_4_pr4
margins, dydx(educ)
pmg sec18_4_ame

* 18.5 poisson
restore
keep if !missing(children, educ, age)
poisson children educ i.female age
pex sec18_5_poisson
margins, at(educ=(8 12 16 20))
pmg sec18_5_margins
margins, dydx(educ)
pmg sec18_5_ame
margins, dydx(educ) at(educ=(8 12 16 20))
pmg sec18_5_slopes

parity_close
