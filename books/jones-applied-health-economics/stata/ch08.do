* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 8
* (original/AHE_2ed_Ch_8.do and original/hausman_alt.do): health and wages, panel estimators.
clear all
do ahe_setup.do
parity_open ch08

use "$dd/AHE_2ed_Ch_8.dta", clear
drop if male ~= 1
psumm sec8_1_summ wage lnwage age exp jbsize hlghq1 sahex sahgd

clonevar y = lnwage
global xvars "age agesqrd exp expsqrd jbsize covmem covnon jobpriv ljtrain widow divsep nvrmar kids04 hlghq1 sahex sahgd prof manag skllnm skllm white deg SouthW London Midland NorthW NorthE Scot Wales yr9293 yr9394 yr9495 yr9596"
global xvars_fe "exp expsqrd jbsize covmem covnon jobpriv ljtrain widow divsep nvrmar kids04 hlghq1 sahex sahgd prof manag skllnm skllm SouthW London Midland NorthW NorthE Scot Wales yr9293 yr9394 yr9495 yr9596"

regress y $xvars
pex sec8_3_ols

sort pid wavenum
xtset pid wavenum
xtreg y $xvars, re
pex sec8_3_re
estimates store raneff
xtreg y $xvars_fe, fe
pex sec8_3_fe
estimates store fixeff
hausman fixeff raneff
psc sec8_3_hausman r(chi2)

* hausman_alt.do: Mundlak-type auxiliary regression (means and deviations)
global depvar y
global varlist "agesqrd exp expsqrd jbsize covmem covnon jobpriv ljtrain widow divsep nvrmar kids04 hlghq1 sahex sahgd prof manag skllnm skllm SouthW London Midland NorthW NorthE Scot Wales"
global id "pid"
local newlist
tokenize $varlist
local i 1
while "``i''" != "" {
    quietly by pid: egen double M`i' = mean(``i'')
    quietly by pid: gen double D`i' = ``i'' - M`i'
    local newlist `newlist' M`i' D`i'
    local i = `i' + 1
}
xtreg y `newlist', re i(pid)
pex sec8_3_aux
tempname b
matrix `b' = e(b)
quietly test M1 = D1, notest
local i 2
while "``i''" != "" {
    if `b'[1, colnumb(`b', "M`i'")] != 0 & `b'[1, colnumb(`b', "D`i'")] != 0 {
        quietly test M`i' = D`i', accum notest
    }
    local i = `i' + 1
}
test
psc sec8_3_hausman_alt r(chi2)
drop `newlist'

* Hausman-Taylor and Amemiya-MaCurdy
xthtaylor y $xvars, endog(hlghq1 sahex sahgd prof manag skllnm skllm deg)
pex sec8_4_ht
estimates store htest
hausman fixeff htest
psc sec8_4_ht_hausman r(chi2)
xthtaylor y $xvars, endog(hlghq1 sahex sahgd prof manag skllnm skllm deg) amacurdy
pex sec8_4_am
estimates store amtest
hausman fixeff amtest
psc sec8_4_am_hausman r(chi2)

parity_close
