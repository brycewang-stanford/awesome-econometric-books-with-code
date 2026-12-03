* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 12 -- instrumental variables regression (ch12.do). R's
* vcovHC(type = "HC1") for an ivreg fit is vce(robust) with small.
clear all
do hk_setup.do
parity_open ch12

import delimited "$hk/CigarettesSW.csv", asdouble clear
gen double rprice = price/cpi
gen double salestax = (taxs - tax)/cpi
gen double rincome = income/population/cpi
gen double cigtax = tax/cpi
gen double lpacks = ln(packs)
gen double lrprice = ln(rprice)
gen double lrincome = ln(rincome)
quietly correlate salestax price
psc sec12_1_cor r(rho)

preserve
keep if year == 1995
regress lrprice salestax, vce(robust)
pex sec12_1_s1
psc sec12_1_s1_r2 e(r2)
predict double lcigp_pred, xb
regress lpacks lcigp_pred, vce(hc3)
pex sec12_1_s2
ivregress 2sls lpacks (lrprice = salestax), vce(robust) small
pex sec12_1_iv
ivregress 2sls lpacks lrincome (lrprice = salestax), vce(robust) small
pex sec12_2_iv2
ivregress 2sls lpacks lrincome (lrprice = salestax cigtax), vce(robust) small
pex sec12_2_iv3
restore

* 12.4 the 1985-1995 differences
keep state year packs price cpi income population taxs tax
reshape wide packs price cpi income population taxs tax, i(state) j(year)
gen double packsdiff = ln(packs1995) - ln(packs1985)
gen double pricediff = ln(price1995/cpi1995) - ln(price1985/cpi1985)
gen double incomediff = ln(income1995/population1995/cpi1995) - ln(income1985/population1985/cpi1985)
gen double salestaxdiff = (taxs1995 - tax1995)/cpi1995 - (taxs1985 - tax1985)/cpi1985
gen double cigtaxdiff = tax1995/cpi1995 - tax1985/cpi1985
ivregress 2sls packsdiff incomediff (pricediff = salestaxdiff), vce(robust) small
pex sec12_4_diff1
ivregress 2sls packsdiff incomediff (pricediff = cigtaxdiff), vce(robust) small
pex sec12_4_diff2
ivregress 2sls packsdiff incomediff (pricediff = salestaxdiff cigtaxdiff), vce(robust) small
pex sec12_4_diff3
predict double u_iv, residuals

regress pricediff salestaxdiff incomediff, vce(robust)
pex sec12_4_rel1
test salestaxdiff
psc sec12_4_F1 r(F)
regress pricediff cigtaxdiff incomediff, vce(robust)
pex sec12_4_rel2
test cigtaxdiff
psc sec12_4_F2 r(F)
regress pricediff incomediff salestaxdiff cigtaxdiff, vce(robust)
pex sec12_4_rel3
test salestaxdiff cigtaxdiff
psc sec12_4_F3 r(F)

regress u_iv incomediff salestaxdiff cigtaxdiff
test salestaxdiff cigtaxdiff
scalar J = 2*r(F)
pnum sec12_4_J J J p chi2tail(1,J) sargan e(N)*e(r2)
quietly ivregress 2sls packsdiff incomediff (pricediff = salestaxdiff cigtaxdiff)
estat overid
display "Sargan from estat overid: " r(sargan)

parity_close
