* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 6 --
* Stata reference run (ch06.do).
clear all
do hp_setup.do
parity_open ch06

use "$hd/bwght.dta", clear
regress bwght cigs faminc
pex sec6_1_scaling_oz
generate double bw16 = bwght/16
regress bw16 cigs faminc
pex sec6_1_scaling_lbs
pex sec6_1_scaling_lbs2
generate double cigs20 = cigs/20
regress bwght cigs20 faminc
pex sec6_1_scaling_packs

use "$hd/hprice2.dta", clear
foreach v in price nox crime rooms dist stratio {
    egen double `v'_sc = std(`v')
}
regress price_sc nox_sc crime_sc rooms_sc dist_sc stratio_sc, noconstant
pex ex6_1
generate double ln_price = log(price)
generate double ln_nox = log(nox)
generate double ln_dist = log(dist)
regress ln_price ln_nox rooms
pex sec6_2_formula_log
regress ln_price ln_nox ln_dist rooms c.rooms#c.rooms stratio
pex ex6_2
test rooms c.rooms#c.rooms
psc ex6_2_ftest r(F)
psc ex6_2_fpval r(p)
* Effects-Manual: rooms 4..8, the other regressors at their means
foreach v in nox dist stratio {
    quietly summarize `v'
    local m_`v' = r(mean)
}
local N0 = _N
set obs `=_N + 5'
forvalues j = 1/5 {
    quietly replace rooms = 3 + `j' in `=`N0' + `j''
    quietly replace ln_nox = log(`m_nox') in `=`N0' + `j''
    quietly replace ln_dist = log(`m_dist') in `=`N0' + `j''
    quietly replace stratio = `m_stratio' in `=`N0' + `j''
}
ppred sec6_5_effects, first(`=`N0' + 1') last(`=`N0' + 5')

use "$hd/attend.dta", clear
regress stndfnl c.atndrte##c.priGPA ACT c.priGPA#c.priGPA c.ACT#c.ACT
pex ex6_3
psc ex6_3_partial _b[atndrte] + 2.59*_b[c.atndrte#c.priGPA]
test atndrte + 2.59*c.atndrte#c.priGPA = 0
psc ex6_3_ftest r(F)
psc ex6_3_fpval r(p)

use "$hd/gpa2.dta", clear
local N0 = _N
set obs `=_N + 3'
local i = `N0'
foreach row in "1200 30 5" "900 20 3" "1400 5 1" {
    local ++i
    tokenize `row'
    quietly replace sat = `1' in `i'
    quietly replace hsperc = `2' in `i'
    quietly replace hsize = `3' in `i'
}
regress colgpa sat hsperc hsize c.hsize#c.hsize
pex sec6_3_predictions
predict double yhat, xb
pnum sec6_3_yhat yhat1 yhat[`N0'+1] yhat2 yhat[`N0'+2] yhat3 yhat[`N0'+3]
ppred ex6_5_ci95, first(`=`N0' + 1') last(`=`N0' + 3') kind(stdp)
ppred ex6_5_pi95, first(`=`N0' + 1') last(`=`N0' + 3') kind(stdf)
ppred ex6_5_ci99, first(`=`N0' + 1') last(`=`N0' + 3') kind(stdp) level(99)
ppred ex6_5_pi99, first(`=`N0' + 1') last(`=`N0' + 3') kind(stdf) level(99)

use "$hd/gpa2.dta", clear
local N0 = _N
set obs `=_N + 13'
forvalues j = 1/13 {
    quietly replace sat = 300 + 100*`j' in `=`N0' + `j''
}
regress colgpa sat
pex sec6_4_band_lin
ppred sec6_4_ci_lin, first(`=`N0' + 1') last(`=`N0' + 13')
regress colgpa sat c.sat#c.sat
pex sec6_4_band_quad
ppred sec6_4_ci_quad, first(`=`N0' + 1') last(`=`N0' + 13')

parity_close
