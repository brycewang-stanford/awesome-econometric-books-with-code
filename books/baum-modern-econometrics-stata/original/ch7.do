
clear all
set scheme stsj

use nedata
mean dpipc, over(state)

regress dpipc i.state

margins state

webuse nlsw88, clear
keep if !missing(wage + race + union)
generate lwage = log(wage)
summarize wage race union tenure, sep(0)

regress lwage i.race i.union
testparm i.race

margins race
margins union
contrast union

margins race, over(union)
marginsplot, ylabel(, angle(0)) ytitle("log wage") legend(position(6) rows(1) size(small))


margins, at(union=(0 1) race=(1 2 3)) contrast(at(r) nowald)

regress lwage i.race##i.union
testparm i.race#i.union

regress lwage i.race i.union ttl_exp
testparm i.race

regress lwage i.race i.union##c.ttl_exp

margins, dydx(ttl_exp) over(union) post
contrast union

regress lwage i.union i.race##c.ttl_exp
testparm i.race#c.ttl_exp

regress lwage c.ttl_exp##i.(union race)
testparm c.ttl_exp#i.(union race)

regress lwage i.union##c.ttl_exp 
margins union, dydx(ttl_exp)

regress lwage c.ttl_exp if !union
predict double unw if e(sample), residual
regress lwage c.ttl_exp if union
predict double nunw if e(sample), residual

generate double allres = unw
replace allres = nunw if !mi(nunw)
sdtest allres, by(union)

regress lwage union tenure i.union#c.tenure, vce(robust)

regress lwage i.union##c.ttl_exp, robust
margins, dydx(ttl_exp) over(union)

webuse turksales, clear
tsset
generate qseas = quarter(dofq(t)) 
summarize sales, meanonly
local mu = r(mean)
regress sales i.qseas

predict double salesSA, residual
replace salesSA = salesSA + `mu'

summarize sales salesSA
label variable salesSA "Sales, seasonally adjusted"
tsline sales salesSA, legend(position(6) rows(1) size(small))


regress sales i.qseas t
testparm i.qseas
predict double salesSADT, residual
replace salesSADT = salesSADT + `mu'
label variable salesSADT "Sales, seasonally adjusted and detrended"
tsline sales salesSADT, yline(`mu') legend(position(6) rows(1) size(small))


webuse nlsw88, clear
generate lwage = log(wage)
label variable lwage "log(wage)"
generate expcat = irecode(ttl_exp,2,6,12,40)
label define yexp 0 "< 2 yr" 1 "2–6 yr" 2 "6–12 yr" 3 "> 12 yr"
label value expcat yexp
summarize i.expcat

regress lwage i.expcat##c.ttl_exp
margins, eydx(ttl_exp) over(expcat) 
predict double lwagehat
label variable lwage "log(wage)"
label variable lwagehat "Predicted log(wage)"


margins, at(ttl_exp=2 expcat=0) at(ttl_exp=2.01 expcat=1) at(ttl_exp=12 expcat=2) at(ttl_exp=12.01 expcat=3)

twoway (line lwagehat ttl_exp if 0.expcat, sort(ttl_exp)) ///
(line lwagehat ttl_exp if 1.expcat) ///
(line lwagehat ttl_exp if 2.expcat) ///
(line lwagehat ttl_exp if 3.expcat), ///
ylabel(, angle(0)) legend(off)


sort ttl_exp
makespline linear ttl_exp, local knotslist(2 6 12)
regress lwage _sp*
predict double lwagespline
label variable lwagespline "Predicted log(wage), linear spline"
twoway line lwagespline ttl_exp, sort(ttl_exp) xline(2) xline(6) xline(12) 


capt drop _bsp*
drop lwagespline
makespline bspline ttl_exp, knotslist(2 6 12) replace
regress lwage _bsp*
predict double lwagespline
label variable lwagespline "Predicted log(wage), B-spline"
twoway line lwagespline ttl_exp, sort(ttl_exp) xline(2) xline(6) xline(12) 

webuse usmacro, clear
generate fedpol = tin(1979q4,1982q1)
regress inflation c.(ogap fedfunds)##i.fedpol
testparm 1.fedpol c.ogap#1.fedpol c.fedfunds#1.fedpol

regress inflation ogap fedfunds
estat sbknown, break(tq(1979q4) tq(1982q1))


