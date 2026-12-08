* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 5
* (original/AHE_2ed_Ch_5.do, APE_probit.do): health and lifestyles in the HALS.
clear all
do ahe_setup.do
parity_open ch05

use "$dd/AHE_2ed_Ch_5.dta", clear
global xvars "death sah nsmoker alqprud sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth married widow divorce seprd single full part unemp sick retd keephse wkshft1 wales north nwest yorks wmids emids anglia swest london scot rural suburb ethwheur male height age age2 housown hou smother mothsmo fathsmo bothsmo alpa alma"
psumm sec5_2_summ $xvars

* partial correlations of lifestyles with social class and education
foreach x in nsmoker alqprud {
    quietly pcorr `x' sc12 sc45
    matrix P = r(p_corr)
    pnum sec5_3_pcorr_sc_`x' sc12 P[1,1] sc45 P[2,1]
    quietly pcorr `x' lhqdg lhqhndA lhqoth lhqnone
    matrix P = r(p_corr)
    pnum sec5_3_pcorr_ed_`x' lhqdg P[1,1] lhqhndA P[2,1] lhqoth P[3,1] lhqnone P[4,1]
}
* means by number of healthy behaviours
egen sumls = rsum(nsmoker alqprud)
global subvars "death sah sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth full part unemp sick retd keephse wkshft1 male age"
psumm sec5_3_ls0 $subvars if sumls == 0
psumm sec5_3_ls1 $subvars if sumls == 1
psumm sec5_3_ls2 $subvars if sumls == 2
quietly pcorr death nsmoker alqprud
matrix P = r(p_corr)
pnum sec5_3_pcorr_death nsmoker P[1,1] alqprud P[2,1]
quietly pcorr sah nsmoker alqprud
matrix P = r(p_corr)
pnum sec5_3_pcorr_sah nsmoker P[1,1] alqprud P[2,1]
foreach x in nsmoker alqprud {
    quietly tab `x' death, chi2
    pnum sec5_3_chi2_`x'_death chi2 r(chi2) p r(p)
    quietly tab `x' sah, chi2
    pnum sec5_3_chi2_`x'_sah chi2 r(chi2) p r(p)
}
* death rates by social class, education, gender and health
foreach x in sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone male sah {
    pby sec5_3_rate_`x' death, by(`x') stats(N mean)
}

global xvar1 "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth part unemp sick retd keephse wkshft1 rural suburb ethwheur height male age age2"
global xvar2 "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth widow divorce seprd single part unemp sick retd keephse wkshft1 wales north nwest yorks wmids emids anglia swest london scot rural suburb ethwheur housown hou height male age age2"
global smiv "smother mothsmo fathsmo bothsmo"
global driv "alpa alma"

* Table 5.1
probit death sah nsmoker alqprud $xvar2 $smiv $driv, nolog
pex sec5_4_t51
pnum sec5_4_t51_ic ll e(ll) aic -2*e(ll)+2*e(k) bic -2*e(ll)+ln(e(N))*e(k)
predict double yhat, xb
gen double yhat2 = yhat^2
quietly probit death sah nsmoker alqprud $xvar2 $smiv $driv yhat2
test yhat2 = 0
psc sec5_4_t51_reset r(chi2)
drop yhat yhat2

* Table 5.2
probit death sah nsmoker alqprud $xvar1, nolog
pex sec5_4_t52
pnum sec5_4_t52_ic ll e(ll) aic -2*e(ll)+2*e(k) bic -2*e(ll)+ln(e(N))*e(k)
predict double yhat, xb
gen double yhat2 = yhat^2
quietly probit death sah nsmoker alqprud $xvar1 yhat2
test yhat2 = 0
psc sec5_4_t52_reset r(chi2)
drop yhat yhat2

* single-equation probits of the four outcomes (log likelihoods of the exogeneity test)
probit sah nsmoker alqprud $xvar2, nolog
pex sec5_4_sah
probit nsmoker $xvar2 $smiv, nolog
pex sec5_4_nsmoker
probit alqprud $xvar2 $driv, nolog
pex sec5_4_alqprud
quietly probit death sah nsmoker alqprud $xvar1
scalar l1 = e(ll)
quietly probit sah nsmoker alqprud $xvar2
scalar l2 = e(ll)
quietly probit nsmoker $xvar2 $smiv
scalar l3 = e(ll)
quietly probit alqprud $xvar2 $driv
scalar l4 = e(ll)
pnum sec5_4_ll l1 l1 l2 l2 l3 l3 l4 l4 restricted l1+l2+l3+l4

* Table 5.5: average partial effects after the univariate probits
quietly probit death sah nsmoker alqprud $xvar1
ape_probit sec5_5_ape_full
quietly probit death $xvar1
ape_probit sec5_5_ape_short

parity_close
