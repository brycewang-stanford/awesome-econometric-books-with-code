* Cameron, Analysis of Economics Data (2022)
* Chapter 15 -- regression with transformed variables (aed_ch15.do).
clear all
do aed_setup.do
parity_open ch15

use "$dd/AED_EARNINGS_COMPLETE.DTA", clear
psumm sec15_1_summ earnings lnearnings age agesq education agebyeduc lnage gender dself dprivate dgovt hours lnhours

* --- 15.2 quadratic (Table 15.1)
regress earnings age education, vce(robust)
pex sec15_2_base
pfit sec15_2_base_fit
regress earnings age agesq education, vce(robust)
pex sec15_2_quad
pfit sec15_2_quad_fit
generate double mequad = _b[age] + 2*_b[agesq]*age
quietly summarize mequad
local ame = r(mean)
quietly summarize age
pnum sec15_2_me turn -_b[age]/(2*_b[agesq]) ame `ame' me25 _b[age]+2*_b[agesq]*25 me65 _b[age]+2*_b[agesq]*65 mem _b[age]+2*_b[agesq]*r(mean)
test age agesq
ptest sec15_2_test F

regress earnings c.age##c.age education, vce(robust)
margins, dydx(*)
pmg sec15_2_margins
margins, dydx(*) atmean
pmg sec15_2_margins_atmean
margins, dydx(*) at(age=25)
pmg sec15_2_margins_at25

* --- 15.3 interactions (Table 15.2)
regress earnings age education agebyeduc, vce(robust)
pex sec15_3_interact
pfit sec15_3_interact_fit
test age agebyeduc
ptest sec15_3_test_age F
test education agebyeduc
ptest sec15_3_test_educ F
correlate age education agebyeduc
matrix C = r(C)
pnum sec15_3_corr r21 C[2,1] r31 C[3,1] r32 C[3,2]

regress earnings c.education##c.age, vce(robust)
margins, dydx(*)
pmg sec15_3_margins
margins, dydx(*) atmean
pmg sec15_3_margins_atmean
margins, dydx(*) at(age=25)
pmg sec15_3_margins_at25

quietly regress earnings age education agebyeduc, vce(robust)
quietly summarize age
scalar meanage = r(mean)
lincom _b[education] + meanage*_b[agebyeduc]
plc sec15_3_lincom
generate double ME_Ed = _b[education] + age*_b[agebyeduc]
quietly summarize ME_Ed
pnum sec15_3_me_ed mean r(mean)
quietly regress earnings age education agebyeduc
pnum sec15_3_me_ed_ages at25 _b[education]+25*_b[agebyeduc] at65 _b[education]+65*_b[agebyeduc]

* --- 15.4-15.6 logs and retransformation
capture program drop pretrans
program define pretrans
    * pretrans <id>: after a log regression; pearnings must exist
    args id
    predict double plnearnings
    local f = exp(e(rmse)^2/2)
    generate double biased = exp(plnearnings)
    generate double corrected = `f'*biased
    psumm `id'_pred earnings pearnings biased corrected
    quietly correlate earnings pearnings biased corrected
    matrix C = r(C)
    pnum `id'_r factor `f' r_pe C[2,1] r_be C[3,1] r_ce C[4,1]
    drop plnearnings biased corrected
end

regress earnings age education, vce(robust)
predict double pearnings
regress lnearnings age education, vce(robust)
pex sec15_4_loglin
pretrans sec15_6_loglin
regress lnearnings lnage education, vce(robust)
pex sec15_4_loglog
pretrans sec15_6_loglog
drop pearnings

regress earnings gender age agesq education dself dgovt lnhours, vce(robust)
pex sec15_6_full
predict double pearnings
regress lnearnings gender age agesq education dself dgovt lnhours, vce(robust)
pex sec15_6_full_log
pretrans sec15_6_full

* --- 15.7 standardized coefficients
regress earnings gender age agesq education dself dgovt lnhours, beta vce(robust)
matrix B = e(beta)
pnum sec15_7_beta gender B[1,1] age B[1,2] agesq B[1,3] education B[1,4] dself B[1,5] dgovt B[1,6] lnhours B[1,7]

parity_close
