* Stock and Watson 4e, Chapter 12 -- the demand for cigarettes (ch12.do).
* ivreg is the authors' (older) command: small-sample statistics.
clear all
do sw_setup.do
parity_open ch12

use "$sw/cig_ch12.dta", clear
sort state year
gen ravgprs = avgprs/cpi
gen rtax = tax/cpi
gen rtaxs = taxs/cpi
gen rtaxso = rtaxs - rtax
gen lpackpc = log(packpc)
gen lravgprs = log(ravgprs)
gen perinc = income/(pop*cpi)
gen lperinc = log(perinc)
gen ltpackpc = log(packpc/packpc[_n-1])
gen ltavgprs = log(ravgprs/ravgprs[_n-1])
gen ltperinc = log(perinc/perinc[_n-1])
gen dtrtaxs = rtaxs - rtaxs[_n-1]
gen dtrtax = rtax - rtax[_n-1]
gen dtrtaxso = rtaxso - rtaxso[_n-1]
keep if year == 1995
psum sec12_0_summ packpc ravgprs rtaxs rtaxso

regress lravgprs rtaxso, r
pex sec12_1_first
regress lpackpc lravgprs, r
pex sec12_2_ols
ivreg lpackpc (lravgprs = rtaxso), r
pex sec12_3_iv
ivreg lpackpc (lravgprs = rtaxso) lperinc, r
pex sec12_4_iv_inc
ivreg lpackpc (lravgprs = rtaxso rtaxs) lperinc, r
pex sec12_5_iv_two

regress ltpackpc ltavgprs ltperinc, r
pex sec12_6_ols
local z1 dtrtaxso
local z2 dtrtax
local z3 dtrtax dtrtaxso
forvalues k = 1/3 {
    ivreg ltpackpc (ltavgprs = `z`k'') ltperinc, r
    pex sec12_7_col`k'
    regress ltavgprs `z`k'' ltperinc, r
    pex sec12_7_col`k'_first
    test `z`k''
    pnum sec12_7_col`k'_F F r(F) p r(p)
}
ivreg ltpackpc (ltavgprs = dtrtax dtrtaxso) ltperinc, r
predict e, resid
regress e dtrtaxso dtrtax ltperinc
test dtrtaxso dtrtax
pnum sec12_8_overid J r(df)*r(F) p chiprob(r(df)-1,r(df)*r(F))

parity_close
