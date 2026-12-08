* Cameron, Analysis of Economics Data (2022)
* Chapter 13 -- case studies for multiple regression.
* The book has no do-file for this chapter. This one was written for the
* StatsPAI port from the metricsAI notebook
* ch13_Case_Studies_for_Multiple_Regression.ipynb (pyfixest), translating
* each covariance choice:
*   pyfixest vcov="HC1"            -> regress ..., vce(robust)
*   vcov="NW", lag=L               -> newey ..., lag(L) on time-set data
*   vcov={"CRV1": g}               -> regress ..., vce(cluster g)
*   IV with vcov="HC1"             -> ivregress 2sls ..., vce(robust) small
*                                     (pyfixest's HC1 has the n/(n-k) factor)
*   HAC Wald test of bk + bl = 1   -> test lnk + lnl = 1 after newey
clear all
do aed_setup.do
parity_open ch13

* --- 13.1 school API
use "$dd/AED_API99.DTA", clear
local V api99 edparent meals englearn yearround credteach emerteach
psumm sec13_1_summ `V'
correlate `V'
matrix C = r(C)
forvalues i = 2/7 {
    forvalues j = 1/`=`i'-1' {
        pnum sec13_1_corr r`i'_`j' C[`i',`j']
    }
}
regress api99 edparent, vce(robust)
pex sec13_1_biv
pfit sec13_1_biv_fit noF
regress api99 edparent meals englearn yearround credteach emerteach, vce(robust)
pex sec13_1_mult

* --- 13.2 Cobb-Douglas (logs recomputed in double, as the notebook does)
use "$dd/AED_COBBDOUGLAS.DTA", clear
drop lnq lnk lnl
foreach v in q k l {
    generate double ln`v' = ln(`v')
}
psumm sec13_2_summ q k l lnq lnk lnl
tsset year
newey lnq lnk lnl, lag(3)
pex sec13_2_cobb
test lnk + lnl = 1
ptest sec13_2_crs F
quietly regress lnq lnk lnl
predict double plnq
generate double q_pred = exp(e(rmse)^2/2)*exp(plnq)
psumm sec13_2_pred q_pred

* --- 13.3 Phillips curve
use "$dd/AED_PHILLIPS.DTA", clear
tsset year
newey inflgdp urate if year < 1970, lag(3)
pex sec13_3_pre
newey inflgdp urate if year >= 1970, lag(5)
pex sec13_3_post
local b2post = _b[urate]
newey inflgdp urate inflgdp1yr if year >= 1970 & !missing(inflgdp1yr), lag(5)
pex sec13_3_aug
local b2 = _b[urate]
local b3 = _b[inflgdp1yr]
regress inflgdp1yr urate if year >= 1970 & !missing(inflgdp1yr)
pex sec13_3_aux
pnum sec13_3_ovb predicted `b2'+`b3'*_b[urate] actual `b2post'

* --- 13.4 automobile fuel efficiency
use "$dd/AED_AUTOSMPG.DTA", clear
psumm sec13_4_summ mpg curbwt hp torque year
regress lmpg lhp lcurbwt ltorque year, vce(cluster mfr)
pex sec13_4_auto

* --- 13.5 RAND health insurance experiment, year 1
use "$dd/AED_HEALTHINSEXP.DTA", clear
keep if year == 1
levelsof plan, local(plans)
foreach p of local plans {
    quietly summarize spending if plan == `p'
    pnum sec13_5_means mean`p' r(mean)
}
regress spending coins25 coins50 coins95 coinsmixed coinsindiv, vce(cluster idfamily)
pex sec13_5_rct
test coins25 coins50 coins95 coinsmixed coinsindiv
ptest sec13_5_joint F

* --- 13.6 health care access: difference in differences
use "$dd/AED_HEALTHACCESS.DTA", clear
foreach h in 0 1 {
    foreach p in 0 1 {
        quietly summarize waz if hightreat == `h' & post == `p'
        local m`h'`p' = r(mean)
    }
}
pnum sec13_6_means c0 `m00' c1 `m01' t0 `m10' t1 `m11' did (`m11'-`m10')-(`m01'-`m00')
regress waz hightreat post postXhigh, vce(cluster idcommunity)
pex sec13_6_did

* --- 13.7 incumbency: regression discontinuity
use "$dd/AED_INCUMBENCY.DTA", clear
regress vote win margin if !missing(vote), vce(robust)
pex sec13_7_rd

* --- 13.8 institutions: IV
use "$dd/AED_INSTITUTIONS.DTA", clear
regress logpgp95 avexpr, vce(robust)
pex sec13_8_ols
regress avexpr logem4, vce(robust)
pex sec13_8_first
pnum sec13_8_firstF F (_b[logem4]/_se[logem4])^2
ivregress 2sls logpgp95 (avexpr = logem4), vce(robust) small
pex sec13_8_iv

parity_close
