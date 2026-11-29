* The Effect (2e), Chapter 14: matching -- Stata reference run of the
* chapter's code. Needs cem and ebalance (SSC). The bootstrap of the
* hand-written IPW regression adjustment is left out (random).
clear all
do effect_setup.do
parity_open ch14

use "$fx/black_politicians.dta", clear
generate id = _n
teffects nnmatch (responded medianhhincom blackpercent leg_democrat) (leg_black), ///
    nneighbor(1) metric(mahalanobis) gen(match)
pex ex14_1_nnmatch

use "$fx/black_politicians.dta", clear
cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)
matrix mm = r(matched)
summarize cem_weights if leg_black == 0 & cem_weights > 0
psc ex14_2_cem_ctrl_n r(N)
psc ex14_2_cem_ctrl_sum r(sum)
regress responded leg_black [iweight = cem_weights]
pex ex14_3_cem_reg

use "$fx/black_politicians.dta", clear
ebalance leg_black medianhhincom blackpercent leg_democrat, targets(2 2 1) g(wt) tolerance(1e-10)
summarize wt if !leg_black
psc ex14_4_eb_max r(max)/r(sum)
regress responded leg_black [pw = wt]
pex ex14_5_eb_reg

use "$fx/black_politicians.dta", clear
logit leg_black medianhhincom blackpercent leg_democrat
pex ex14_6_logit
predict double ps, pr
summarize ps if leg_black
replace ps = . if ps < r(min) | ps > r(max)
generate double ipw = 1/ps if leg_black
replace ipw = 1/(1 - ps) if !leg_black
regress responded leg_black [pw = ipw]
pex ex14_7_ipw_trim
teffects ipw (responded) (leg_black medianhhincom blackpercent leg_democrat, logit)
pex ex14_8_teffects_ipw, eq(ATE)

* CEM weights, then regression with interactions
use "$fx/black_politicians.dta", clear
cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)
regress responded i.treat_out##i.leg_black nonblacknonwhite leg_democrat leg_senator ///
    south blackpercent black_medianhh white_medianhh statessquireindex totalpop ///
    urbanpercent [iweight = cem_weights]
pex ex14_9_cem_interact

* Inverse-probability-weighted regression adjustment by hand
use "$fx/black_politicians.dta", clear
logit leg_black medianhhincom blackpercent leg_democrat
predict double ps, pr
summarize ps if leg_black
replace ps = . if ps < r(min) | ps > r(max)
generate double ipw = 1/ps if leg_black
replace ipw = 1/(1 - ps) if !leg_black
regress responded medianhhincom blackpercent leg_democrat [pw = ipw] if !leg_black
predict double untreated_outcome
regress responded medianhhincom blackpercent leg_democrat [pw = ipw] if leg_black
predict double treated_outcome
summarize untreated_outcome
local u = r(mean)
summarize treated_outcome
psc ex14_10_ipwra_hand r(mean) - `u'

use "$fx/black_politicians.dta", clear
teffects ipwra (responded medianhhincom blackpercent leg_democrat) ///
    (leg_black medianhhincom blackpercent leg_democrat, logit)
pex ex14_11_teffects_ipwra, eq(ATE)
parity_close
