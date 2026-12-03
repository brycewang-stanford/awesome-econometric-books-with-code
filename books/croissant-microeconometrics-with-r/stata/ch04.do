* Croissant, Microeconometrics with R, Chapter 4 (ch04.do).
clear all
do mx_setup.do
parity_open ch04

use "$mx/wine.dta", clear
replace score = score/100
gen x = cases
gen y = price
gen w = x*0.009
gen q = y*1.5
foreach v in x w y q {
    gen l`v' = log(`v')
}

* 4.1
foreach m in "y x" "y w" "q x" "q w" "y lx" "y lw" "q lx" "ly x" "ly w" "lq w" "ly lx" "ly lw" "lq lx" "lq lw" {
    tokenize `m'
    local a = cond(substr("`1'",1,1)=="l", "l", "n") + cond(substr("`2'",1,1)=="l", "l", "n")
    local yy = subinstr("`1'", "l", "", 1)
    local xx = subinstr("`2'", "l", "", 1)
    regress `1' `2'
    pex sec4_1_`a'_`yy'`xx'
    if "`a'" == "ln" & "`yy'`xx'" == "yx" psc sec4_1_exp_int exp(_b[_cons])
}
regress price age
pex sec4_1_age

* 4.2  vineyard: 1 no 2 yes; region: napavalley 2, sonoma 4
gen vyd = vineyard == 2
gen lprice = log(price)
gen vineyardno = 1 - vyd
gen vineyardyes = vyd
summarize price if vyd == 0, meanonly
scalar m0 = r(mean)
summarize price if vyd == 1, meanonly
pnum sec4_2_means no m0 yes r(mean)
regress price vyd
pex sec4_2_vyd
regress price vineyardno vineyardyes, noconstant
pex sec4_2_vyd_noint
regress lprice vyd
pex sec4_2_log_bin
gen reg_napavalley = region == 2
gen reg_sonoma = region == 4
gen reg_Other = 1 - reg_napavalley - reg_sonoma
foreach r in napavalley sonoma Other {
    summarize price if reg_`r', meanonly
    scalar mp_`r' = r(mean)
    summarize lprice if reg_`r', meanonly
    scalar lp_`r' = r(mean)
}
pnum sec4_2_reg_means mprice_napavalley mp_napavalley lprice_napavalley lp_napavalley mprice_sonoma mp_sonoma lprice_sonoma lp_sonoma mprice_Other mp_Other lprice_Other lp_Other
regress price reg_napavalley reg_sonoma reg_Other, noconstant
pex sec4_2_lin_1
regress price reg_sonoma reg_Other
pex sec4_2_lin_2
regress price reg_napavalley reg_sonoma
pex sec4_2_lin_2b
regress lprice reg_napavalley reg_sonoma reg_Other, noconstant
pex sec4_2_log_3
regress lprice reg_napavalley reg_sonoma
pex sec4_2_log_2

* 4.3
gen lcases = log(cases)
regress lprice lcases reg_napavalley reg_sonoma
pex sec4_3_di_us
gen prodcubm = cases*0.009
gen prod_score = prodcubm*score
gen prod_age = prodcubm*age
regress price prod_score
pex sec4_3_mult
regress price prodcubm score prod_score
pex sec4_3_add_mult
regress price prodcubm age prod_age
pex sec4_3_inter_age

* 4.4 general model
gen lscore = log(score)
gen lprodcubm = log(prodcubm)
gen lscore_lprod = lscore*lprodcubm
gen sonoma_lscore = reg_sonoma*lscore
gen other_lscore = reg_Other*lscore
regress lprice reg_sonoma reg_Other lscore lprodcubm vyd lscore_lprod sonoma_lscore other_lscore
pex sec4_4_general
gen inv = 1/score
gen a1 = inv
gen a2 = lprodcubm*inv
gen a3 = reg_sonoma*inv
gen a4 = reg_Other*inv
forvalues j = 1/4 {
    quietly summarize a`j'
    local m`j' = r(mean)
}
lincom `m1'*lscore + `m2'*lscore_lprod + `m3'*sonoma_lscore + `m4'*other_lscore
plc sec4_4_ame_score
quietly summarize lscore
lincom lprodcubm + `r(mean)'*lscore_lprod
plc sec4_4_ame_lprod

* 4.4 Kuznets
use "$mx/kuznets.dta", clear
gen lgnp = log(gnp)
gen lgnp2 = lgnp^2
regress varlog lgnp lgnp2
pex sec4_4_kuznets
forvalues i = 1/3 {
    local c1 = 1/gnp[`i']
    local c2 = 2*log(gnp[`i'])/gnp[`i']
    lincom `c1'*lgnp + `c2'*lgnp2
    plc sec4_4_me_`i'
}
gen a1 = 1/gnp
gen a2 = 2*log(gnp)/gnp
quietly summarize a1
local m1 = r(mean)
quietly summarize a2
local m2 = r(mean)
lincom `m1'*lgnp + `m2'*lgnp2
plc sec4_4_ame
quietly summarize gnp
local c1 = 1/r(mean)
local c2 = 2*log(r(mean))/r(mean)
lincom `c1'*lgnp + `c2'*lgnp2
plc sec4_4_mem

parity_close
