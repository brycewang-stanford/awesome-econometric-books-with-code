* Foundations (2020), Sections 2-5 on the U.S. Senate data (Cattaneo,
* Frandsen and Titiunik 2015) -- Stata reference run of the authors'
* CIT_2020_CUP_senate.do.
clear all
do cit_setup.do
parity_open ch06
use "$cit/CIT_2020_CUP_senate.dta", clear
rename demmv X
rename demvoteshfor2 Y
gen T = .
replace T = 0 if X < 0 & X != .
replace T = 1 if X >= 0 & X != .

* Section 2: Figures 3a-3b, Table 1
rdplot Y X, nbins(2500 500) p(0) hide
prplot sec6_3_figa
rdplot Y X if abs(X) <= 50, nbins(2500 500) p(4) hide
prplot sec6_3_figb
psum sec6_1_tab X Y T presdemvoteshlag1 demvoteshlag1 demvoteshlag2 demwinprv1 ///
    demwinprv2 dmidterm dpresdem dopen

* Section 3: Table 2, Figure 6, Snippets 2-7
preserve
rdplot Y X, nbins(20 20) genvars support(-100 100) hide
pbins sec6_2_tab
restore
rdplot Y X, nbins(20 20) binselect(esmv) hide
prplot sec6_6_fig
local s = 2
foreach opt in "nbins(20 20) binselect(es)" "nbins(20 20) binselect(qs)" ///
    "binselect(es)" "binselect(qs)" "binselect(esmv)" "binselect(qsmv)" {
    rdplot Y X, `opt' hide
    prplot ex6_`s'
    local ++s
}

* Section 4: Snippets 8-26 (bandwidth 10 in the hand-made estimates)
reg Y X if X < 0 & X >= -10
pex ex6_8_left
local left = _b[_cons]
reg Y X if X >= 0 & X <= 10
pex ex6_8_right
psc ex6_8 _b[_cons] - `left'
gen T_X = X * T
reg Y X T T_X if X >= -10 & X <= 10
pex ex6_9
gen weights = .
replace weights = (1 - abs(X / 10)) if X < 0 & X >= -10
replace weights = (1 - abs(X / 10)) if X >= 0 & X <= 10
reg Y X [aw = weights] if X < 0 & X >= -10
pex ex6_11_left
local left = _b[_cons]
reg Y X [aw = weights] if X >= 0 & X <= 10
pex ex6_11_right
psc ex6_11 _b[_cons] - `left'
rdrobust Y X, kernel(uniform) p(1) h(10)
prd ex6_12
rdrobust Y X, kernel(triangular) p(1) h(10)
prd ex6_13
rdrobust Y X, kernel(triangular) p(2) h(10)
prd ex6_14
rdbwselect Y X, kernel(triangular) p(1) bwselect(mserd)
prbw ex6_15 mserd
rdbwselect Y X, kernel(triangular) p(1) bwselect(msetwo)
prbw ex6_16 msetwo
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd)
prd ex6_17
rdrobust Y X
prd ex6_18
local bandwidth = e(h_l)
rdplot Y X if abs(X) <= `bandwidth', p(1) h(`bandwidth') kernel(triangular) hide
prplot ex6_19
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) scaleregul(0)
prd ex6_20
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) all
prd ex6_22
rdrobust Y X, kernel(triangular) p(1) bwselect(cerrd)
prd ex6_23
rdbwselect Y X, kernel(triangular) p(1) all
prbw ex6_24 mserd msetwo msesum msecomb1 msecomb2 cerrd certwo cersum cercomb1 cercomb2
global covariates "presdemvoteshlag1 demvoteshlag1 demvoteshlag2 demwinprv1 demwinprv2 dmidterm dpresdem dopen"
rdbwselect Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
prbw ex6_25 mserd
rdrobust Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
prd ex6_26

* Section 5: Figure 16, Snippet 29, Table 4, Snippet 30, Figure 17,
*            Snippets 31-34, Tables 5-6
foreach y of global covariates {
    rdplot `y' X, hide
    prplot sec6_16_fig_`y'
}
rdrobust demvoteshlag1 X
prd ex6_29
foreach y of global covariates {
    rdrobust `y' X, all
    prd sec6_4_tab_`y'
}
foreach y of global covariates {
    rdrobust `y' X, all bwselect(cerrd)
    prd sec6_4_cer_`y'
}
rdrobust demvoteshlag1 X
local bandwidth = e(h_l)
rdplot demvoteshlag1 X if abs(X) <= `bandwidth', h(`bandwidth') p(1) kernel(triangular) hide
prplot ex6_30
foreach y of global covariates {
    rdrobust `y' X
    local bandwidth = e(h_l)
    rdplot `y' X if abs(X) <= `bandwidth', p(1) kernel(triangular) hide
    prplot sec6_17_fig_`y'
}
bitesti 102 52 1/2
psc ex6_31 r(p)
rddensity X
prdens ex6_32
rdrobust Y X if X >= 0, c(1)
prd ex6_33
forvalues x = -3(1)3 {
    if `x' > 0 local condition "if X >= 0"
    else if `x' < 0 local condition "if X < 0"
    else local condition ""
    rdrobust Y X `condition', c(`x')
    local nm = cond(`x' < 0, "m`=-`x''", "`x'")
    prd sec6_5_tab_c`nm'
}
rdrobust Y X if abs(X) >= 0.3
prd ex6_34
forvalues k = 0(0.1)0.5 {
    rdrobust Y X if abs(X) >= `k'
    prd sec6_6_tab_d`=round(10 * `k')'
    count if abs(X) < `k' & X < 0
    psc sec6_6_tab_d`=round(10 * `k')'_nl r(N)
    count if abs(X) < `k' & X >= 0
    psc sec6_6_tab_d`=round(10 * `k')'_nr r(N)
}
parity_close
