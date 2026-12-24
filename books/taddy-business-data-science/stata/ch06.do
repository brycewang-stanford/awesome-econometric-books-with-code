* Taddy, Business Data Science (2019), Chapter 6 -- Stata reference run.
* oj.R (Frisch-Waugh-Lovell), abortion.R and orthoML.R (lasso with
* controls, double ML), ORhealth.R (HTE lasso), dominicks-beer.R (fixed
* effects, lasso, double ML), basque.R (lasso synthetic control).
* Run ch06_controls.py first: it writes the designs, folds and penalty
* paths to $bds/csv.
* Packages: lassopack (rlasso), reghdfe.
version 18
clear all
set more off
set maxvar 5000
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch06

capture program drop xfit
program define xfit
    * xfit <newvar>, y(<var>) x(<varlist>): out-of-fold predictions of the
    * plug-in lasso (heteroskedastic loadings, lasso not post-lasso) over the
    * folds in variable fold
    syntax name(name=out), y(varname) x(varlist)
    quietly summarize fold
    local K = r(max)
    quietly gen double `out' = .
    forvalues k = 1/`K' {
        capture drop xf_p
        quietly rlasso `y' `x' if fold != `k', robust lassopsi
        quietly predict double xf_p if fold == `k', xb lasso
        quietly replace `out' = xf_p if fold == `k'
    }
    drop xf_p
end

capture program drop plr
program define plr, rclass
    * plr <ry> <rd>: partialling-out estimate sum(ry rd)/sum(rd^2) and its
    * standard error sqrt(mean(((ry - b rd) rd)^2) / mean(rd^2)^2 / n)
    tempvar a b c
    quietly gen double `a' = `1'*`2'
    quietly gen double `b' = `2'^2
    quietly summarize `a'
    local s1 = r(sum)
    quietly summarize `b'
    local th = `s1'/r(sum)
    local J = r(mean)
    local n = r(N)
    quietly gen double `c' = ((`1' - `th'*`2')*`2')^2
    quietly summarize `c'
    return scalar b = `th'
    return scalar se = sqrt(r(mean)/`J'^2/`n')
    return scalar N = `n'
end

* 6.1 orange juice: controls and Frisch-Waugh-Lovell
import delimited using "$bds/oj.csv", clear asdouble case(preserve)
gen double lsales = ln(sales)
gen double lp = ln(price)
encode brand, gen(b)
regress lsales lp
pex sec6_1_base
regress lsales i.b lp
pex sec6_1_brand
regress lp i.b
predict double phat, xb
gen double presid = lp - phat
regress lsales presid
pex sec6_1_resid
regress lsales phat lp
pex sec6_1_resid2
regress lsales i.b
predict double sresid, resid
regress sresid presid, noconstant
pex sec6_1_resid3

* 6.2 abortion and crime
import delimited using "$bds/us_cellphone.csv", clear asdouble
gen double phone = 5*subscribers/(1000*pop)
gen t = year - 1985
keep t phone
tempfile cell
save `cell'
import delimited using "$bds/csv/abortion.csv", clear asdouble
drop if inlist(state, 2, 9, 12)
keep if year > 84 & year < 98
replace pop = ln(pop)
gen t = year - 85
merge m:1 t using `cell', nogenerate keep(match)
local ctrl pop prison police ur inc pov afdc gun beer
regress y_murd a_murd t i.state `ctrl'
pest sec6_2_orig _b[a_murd] _se[a_murd] e(N)
regress y_murd phone i.state t `ctrl'
pest sec6_2_tech _b[phone] _se[phone] e(N)

import delimited using "$bds/csv/abortion_lasso.csv", clear asdouble case(preserve)
quietly ds y d dhat dres fold, not
local x `r(varlist)'
regress y d `x'
pest sec6_2_interact _b[d] _se[d] e(N)

* naive lasso: d's coefficient at the 1se penalty
import delimited using "$bds/csv/abortion_naive_lambda.csv", clear asdouble
mkmat lambda, matrix(Ln)
import delimited using "$bds/csv/abortion_treat_lambda.csv", clear asdouble
mkmat lambda, matrix(Lt)
import delimited using "$bds/csv/abortion_causal_lambda.csv", clear asdouble
mkmat lambda, matrix(Lc)
import delimited using "$bds/csv/abortion_lasso.csv", clear asdouble case(preserve)
drop dhat dres
cvlam y d `x', lambda(Ln) fold(fold)
local i1se = r(i1se)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
local cv1se = r(cv1se)
lampath y d `x', lambda(Ln)
local bd = _LB[`i1se', colnumb(_LB, "d")]
pnum sec6_2_naive lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cv1se' d `bd'

* treatment lasso, dhat at the CV minimum
cvlam d `x', lambda(Lt) fold(fold)
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
lampath d `x', lambda(Lt)
matrix bt = _LB[`imin', 1...]
matrix score double dhat = bt
quietly correlate dhat d
pnum sec6_2_treat lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' r2 r(rho)^2
gen double dres = d - dhat
regress y dres
pex sec6_2_dres
regress y d dhat
pex sec6_2_ddhat

* lasso with dhat unpenalized
cvlam y d dhat `x', lambda(Lc) fold(fold) free(dhat)
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
lampath y d dhat `x', lambda(Lc) free(dhat)
local bd = _LB[`imin', colnumb(_LB, "d")]
pnum sec6_2_causal lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' d `bd'

* double ML with the plug-in lasso on the same folds
xfit yh, y(y) x(`x')
xfit dh, y(d) x(`x')
gen double ry = y - yh
gen double rd = d - dh
plr ry rd
pest sec6_2_dml r(b) r(se) r(N)

* 6.3 OHIE: linear HTE lasso, numhh and d unpenalized
import delimited using "$bds/csv/ohie_hte_lambda.csv", clear asdouble
mkmat lambda, matrix(Lh)
import delimited using "$bds/csv/ohie_hte.csv", clear asdouble case(preserve)
unab h : h*
unab dh : dh*
cvlam y h1 h2 d `h' `dh', lambda(Lh) fold(fold) free(h1 h2 d)
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
lampath y h1 h2 d `h' `dh', lambda(Lh) free(h1 h2 d)
* average effect: gamma_d + mean(x)'gamma_dx
local ate = _LB[`imin', colnumb(_LB, "d")]
foreach v of local h {
    quietly summarize `v'
    local ate = `ate' + r(mean) * _LB[`imin', colnumb(_LB, "d`v'")]
}
pnum sec6_3_hte lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' ate `ate'
* the CV error at this program's own minimum (two neighbouring penalties tie)
local hte_cvm = `cvmin'
psc sec6_3_hte_cvm `hte_cvm'

* 6.4 beer: fixed effects on all the data and on the subsample
import delimited using "$bds/csv/beer.csv", clear asdouble case(preserve)
reghdfe lmove lp, absorb(STORE UPC WEEK) keepsingletons
local bfull = _b[lp]
import delimited using "$bds/csv/beer_lambda.csv", clear asdouble
mkmat lambda, matrix(Lb)
import delimited using "$bds/csv/beer_small.csv", clear asdouble case(preserve)
regress lmove lp
pex sec6_4_marg
reghdfe lmove lp, absorb(STORE UPC WEEK) keepsingletons
pnum sec6_4_fe full `bfull' subsample _b[lp]

* naive lasso: lp unpenalized, no standardization
unab c : c*
cvlam lmove lp `c', lambda(Lb) fold(fold) free(lp) unstd
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
lampath lmove lp `c', lambda(Lb) free(lp) unstd
local blp = _LB[`imin', colnumb(_LB, "lp")]
pnum sec6_4_naive lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' lp `blp'

* double ML
xfit yh, y(lmove) x(`c')
xfit dh, y(lp) x(`c')
gen double ry = lmove - yh
gen double rd = lp - dh
plr ry rd
pest sec6_4_dml r(b) r(se) r(N)

* 6.5 Basque synthetic control: lasso on the other regions' pre-1969 GDP,
* leave-one-out CV, and the placebo runs
import delimited using "$bds/csv/basque_wide.csv", clear asdouble case(preserve)
gen fold = _n if year <= 1968
local regions 17 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 18
local args
foreach r of local regions {
    preserve
    import delimited using "$bds/csv/basque_lambda_`r'.csv", clear asdouble
    mkmat lambda, matrix(Lr)
    restore
    local others
    foreach q of local regions {
        if `q' != `r' local others `others' r`q'
    }
    quietly cvlam r`r' `others' if year <= 1968, lambda(Lr) fold(fold)
    local imin = r(imin)
    local lmin = r(lmin)
    local cvmin = r(cvmin)
    local l1se = r(l1se)
    quietly lampath r`r' `others' if year <= 1968, lambda(Lr)
    matrix bs = _LB[`imin', 1...]
    matrix score double y0hat = bs
    gen double gap = y0hat - r`r'
    quietly summarize gap if year > 1968
    local args `args' r`r' `=r(mean)'
    if `r' == 17 {
        lamnz, row(`imin')
        pnum sec6_5_basque lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' nzero_sel r(nz)
        plamcoef sec6_5_basque, row(`imin')
    }
    drop y0hat gap
}
pnum sec6_5_placebo `args'

parity_close
