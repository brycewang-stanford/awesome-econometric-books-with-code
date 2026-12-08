* Verbeek, A Guide to Modern Econometrics, Chapter 10 (ch10.do).
clear all
do vb_setup.do
parity_open ch10

use "$dta/males.dta", clear
xtset NR YEAR
replace EXPER2 = EXPER^2
recast double EXPER2
replace EXPER2 = EXPER^2
local x SCHOOL EXPER EXPER2 UNION MAR BLACK HISP PUB
xtreg WAGE `x', be
pex ex10_2_be
xtreg WAGE `x', fe
pex ex10_2_fe
estimates store fe
regress WAGE `x'
pex ex10_2_ols
xtreg WAGE `x', re
pex ex10_2_re
estimates store re
hausman fe re
psc ex10_2_hausman r(chi2)

parity_close
