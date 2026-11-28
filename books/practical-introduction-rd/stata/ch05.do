* Foundations (2020), Section 5: validation and falsification -- Stata
* reference run of CIT_2020_CUP_polecon.do (Meyersson 2014).
clear all
do cit_setup.do
parity_open ch05
use "$cit/CIT_2020_CUP_polecon.dta", clear

* Figure 16  RD plots of predetermined covariates
foreach y of varlist lpop1994 partycount vshr_islam1994 i89 merkezp merkezi {
    rdplot `y' X, hide
    prplot sec5_16_fig_`y'
}

* Snippet 29  rdrobust on lpop1994
rdrobust lpop1994 X
prd ex5_29

* Table 4  Formal continuity-based analysis of covariates (and with the
*          CER-optimal bandwidth, not reported in the text)
global covariates "hischshr1520m i89 vshr_islam1994 partycount lpop1994 merkezi merkezp subbuyuk buyuk"
foreach y of global covariates {
    rdrobust `y' X, all
    prd sec5_4_tab_`y'
}
foreach y of global covariates {
    rdrobust `y' X, all bwselect(cerrd)
    prd sec5_4_cer_`y'
}

* Snippet 30  The rdplot of the rdrobust fit for lpop1994
rdrobust lpop1994 X
local bandwidth = e(h_l)
rdplot lpop1994 X if abs(X) <= `bandwidth', h(`bandwidth') p(1) kernel(triangular) hide
prplot ex5_30

* Figure 17  Local linear RD fits of predetermined covariates
foreach y of varlist lpop1994 partycount vshr_islam1994 i89 {
    rdrobust `y' X
    local bandwidth = e(h_l)
    rdplot `y' X if abs(X) <= `bandwidth', p(1) kernel(triangular) hide
    prplot sec5_17_fig_`y'
}

* Snippet 31  Binomial test
bitesti 100 53 1/2
psc ex5_31 r(p)

* Snippet 32 (Figure 19)  Density test
rddensity X
prdens ex5_32

* Snippet 33  Placebo cutoff at 1
rdrobust Y X if X >= 0, c(1)
prd ex5_33

* Table 5 (Figure 20)  Placebo cutoffs -3, ..., 3
forvalues x = -3(1)3 {
    if `x' > 0 local condition "if X >= 0"
    else if `x' < 0 local condition "if X < 0"
    else local condition ""
    rdrobust Y X `condition', c(`x')
    local nm = cond(`x' < 0, "m`=-`x''", "`x'")
    prd sec5_5_tab_c`nm'
}

* Snippet 34  Donut hole of radius 0.3
rdrobust Y X if abs(X) >= 0.3
prd ex5_34

* Table 6 (Figure 21)  Donut holes of radius 0, 0.1, ..., 0.5
forvalues k = 0(0.1)0.5 {
    rdrobust Y X if abs(X) >= `k'
    prd sec5_6_tab_d`=round(10 * `k')'
}

* Figure 22  Sensitivity to the bandwidth
local i = 1
foreach h in 17.239 34.478 11.629 23.258 {
    rdrobust Y X, h(`h')
    prd sec5_22_fig_h`i'
    local ++i
}
parity_close
