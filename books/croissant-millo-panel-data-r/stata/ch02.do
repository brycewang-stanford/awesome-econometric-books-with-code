* Croissant and Millo, Panel Data Econometrics with R, Chapter 2 (ch02.do).
clear all
do cm_setup.do
parity_open ch02

use "$cm/TobinQ.dta", clear
xtset cusip year

* Example 2-1
regress ikn qn
pex ex2_1_pooling
xtreg ikn qn, fe
pex ex2_1_within
scalar ssr_w = e(rss)
scalar bW = _b[qn]
predict u, u
gen a = u + _b[_cons]
preserve
bysort cusip (year): keep if _n == 1
summarize a, meanonly
scalar abar = r(mean)
pnum ex2_1_fixef a1 a[1] a2 a[2] a3 a[3] a4 a[4] a5 a[5] a6 a[6]
pnum ex2_1_fixef_dmean a1 a[1]-abar a2 a[2]-abar a3 a[3]-abar a4 a[4]-abar a5 a[5]-abar a6 a[6]-abar
pnum ex2_1_fixef_dfirst a1 a[2]-a[1] a2 a[3]-a[1] a3 a[4]-a[1] a4 a[5]-a[1] a5 a[6]-a[1] a6 a[7]-a[1]
restore
xtreg ikn qn, be
pex ex2_1_between
scalar bB = _b[qn]
scalar ssr_b = e(rss)
regress ikn i.cusip qn
pex ex2_1_lsdv

* Example 2-2
xtreg ikn qn, re
pex ex2_2_swar
pnum ex2_2_ercomp sigma2_e e(sigma_e)^2 sigma2_u e(sigma_u)^2 theta e(theta)
revariant ikn qn, id(cusip) method(amemiya)
pex ex2_2_amemiya
pnum ex2_2_amemiya_comp sigma2_e r(sigma2_e) sigma2_u r(sigma2_u) theta r(theta)
revariant ikn qn, id(cusip) method(nerlove)
pex ex2_2_nerlove
pnum ex2_2_nerlove_comp sigma2_e r(sigma2_e) sigma2_u r(sigma2_u) theta r(theta)

* Example 2-8: two-way random effects (plm's components, by hand)
retwoway ikn qn, id(cusip) time(year) method(swar)
pex ex2_8_swar
pnum ex2_8_swar_comp sigma_idios sqrt(r(s2_idios)) sigma_id sqrt(r(s2_id)) sigma_time sqrt(r(s2_time)) theta_id r(theta_id) theta_time r(theta_time) theta_total r(theta_total)
retwoway ikn qn, id(cusip) time(year) method(amemiya)
pex ex2_8_amemiya
pnum ex2_8_amemiya_comp sigma_idios sqrt(r(s2_idios)) sigma_id sqrt(r(s2_id)) sigma_time sqrt(r(s2_time)) theta_id r(theta_id) theta_time r(theta_time) theta_total r(theta_total)
retwoway ikn qn, id(cusip) time(year) method(nerlove)
pex ex2_8_nerlove
pnum ex2_8_nerlove_comp sigma_idios sqrt(r(s2_idios)) sigma_id sqrt(r(s2_id)) sigma_time sqrt(r(s2_time)) theta_id r(theta_id) theta_time r(theta_time) theta_total r(theta_total)

* Example 2-3
summarize qn
scalar xbar = r(mean)
scalar SxxTot = r(Var)*(r(N)-1)
bysort cusip: egen xm = mean(qn)
gen w2 = (qn - xm)^2
gen b2 = (xm - xbar)^2
summarize w2, meanonly
scalar SxxW = r(sum)
summarize b2, meanonly
scalar SxxB = r(sum)
scalar pondW = SxxW/SxxTot
scalar smxt2 = ssr_b*35/(188-2)
scalar sidios2 = ssr_w/(188*(35-1)-1)
scalar phi = sqrt(sidios2/smxt2)
scalar pondW2 = SxxW/(SxxW + phi^2*SxxB)
pnum ex2_3_weights pondW_ols pondW b_ols pondW*bW+(1-pondW)*bB pondW_gls pondW2 b_gls pondW2*bW+(1-pondW2)*bB

* Examples 2-4 to 2-7: within, random, pooling, between slopes and ercomp
capture program drop four
program define four
    args id y x
    quietly xtreg `y' `x', fe
    local fe = _b[`x']
    quietly xtreg `y' `x', re
    local re = _b[`x']
    tempname th
    capture matrix `th' = e(theta)
    if _rc | colsof(`th') == 1 {
        local tmin = e(theta)
        local tmax = e(theta)
    }
    else {
        local tmin = `th'[1,1]
        local tmax = `th'[1,5]
    }
    local s2e = e(sigma_e)^2
    local s2u = e(sigma_u)^2
    quietly regress `y' `x'
    local po = _b[`x']
    quietly xtreg `y' `x', be
    local be = _b[`x']
    pnum `id'_slopes fe `fe' re `re' pooled `po' be `be'
    pnum `id'_ercomp sigma2_e `s2e' sigma2_u `s2u' theta_min `tmin' theta_max `tmax'
end

use "$cm/ForeignTrade.dta", clear
xtset country year
four ex2_4 imports gnp

use "$cm/TurkishBanks.dta", clear
egen nmiss = rowmiss(_all)
drop if nmiss
gen lcost = ln(cost)
gen loutput = ln(output)
xtset id year
four ex2_5 lcost loutput

use "$cm/TexasElectr.dta", clear
gen lcost = ln(explab + expfuel + expcap)
gen loutput = ln(output)
encode id, gen(nid)
xtset nid year
four ex2_6 lcost loutput

use "$cm/DemocracyIncome25.dta", clear
xtset country year
gen lincome = L.income
four ex2_7 democracy lincome
parity_close
