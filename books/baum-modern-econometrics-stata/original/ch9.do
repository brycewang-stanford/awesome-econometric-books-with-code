clear all 
set scheme stsj


use traffic
xtsum fatal beertax spircons unrate perincK state year

xtreg fatal beertax spircons unrate perincK, fe

xtreg fatal beertax spircons unrate perincK i.year, fe
testparm i.year

xtreg fatal beertax spircons unrate perincK, be

xtreg fatal beertax spircons unrate perincK, re

xtreg fatal beertax spircons unrate perincK, fe
estimates store fix
quietly xtreg fatal beertax spircons unrate perincK, re
estimates store ran
hausman fix ran

xtreg fatal beertax spircons unrate perincK i.year i.reg, cre
test [xit_vars]2.reg [xit_vars]3.reg [xit_vars]4.reg

webuse nlswork
xtset
xtreg ln_wage south ttl_exp tenure i.occ_code, fe absorb(year ind_code)
testparm i.occ_code

use traffic, clear
tsset
xtabond2 fatal L.fatal spircons i.year, ///
gmmstyle(L.fatal) ///
ivstyle(spircons i.year) twostep robust noleveleq

xtabond2 fatal L.fatal spircons i.year, ///
gmmstyle(L.fatal) ///
ivstyle( spircons i.year, equation(level)) twostep robust 


use 4klem_wide_defl, clear
tsset
summarize *d year, separator(5)

forvalues i = 32/35 {
        local eqn "`eqn' (pi`i'd L.pi`i'd pk`i'd pl`i'd pe`i'd pm`i'd) "
}
sureg `eqn', corr

test ([pi32d]pe32d = [pi33d]pe33d) ([pi32d]pe32d = [pi34d]pe34d) ///
     ([pi32d]pe32d = [pi35d]pe35d)

constraint define 1 [pi32d]pe32d = [pi33d]pe33d
constraint define 2 [pi32d]pe32d = [pi34d]pe34d
constraint define 3 [pi32d]pe32d = [pi35d]pe35d
sureg `eqn', notable c(1 2 3)



webuse grunfeld, clear
tsset
keep if company<5
tsset company year
rolling _b, window(8) saving(roll_invest, replace) nodots: ///
   regress mvalue invest kstock time 
use roll_invest, clear
tsset company start
describe
use roll_invest, clear
tsset company end
label variable end "End year of rolling window"
label variable _b_invest "Coefficient on current investment"
xtline _b_invest, yline(0) ///
byopts(title(Moving coefficient of investment on market value)) 


