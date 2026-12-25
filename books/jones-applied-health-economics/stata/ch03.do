* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapters 3 and 12
* (original/AHE_2ed_Ch_3&12.do): models of health care costs and their evaluation.
clear all
do ahe_setup.do
parity_open ch03

use "$dd/AHE_2ed_Ch_3.dta", clear
psumm sec3_1_summ totexp
quietly count if totexp > 0
pnum sec3_1_pos N r(N)
drop if totexp == 0
pdetail sec3_1_detail totexp

clonevar y = totexp
clonevar lny = ltotexp
gen sqrty = y^0.5
global xvars age female income suppins phylim actlim totchr
quietly reg totexp $xvars
gen insamp = 1 if e(sample)
drop if insamp ~= 1
global v = 100
xtile idq = dupersid, nq($v)

* the book's helper programs, exporting what they display
program define lnkt
    * lnkt <id> <depvar> <prediction>: link test (regress y p p^2, robust; p-value of p^2)
    args id y xbhat
    tempvar xbhat2
    gen double `xbhat2' = `xbhat'*`xbhat'
    quietly reg `y' `xbhat' `xbhat2', robust
    quietly test `xbhat2'
    pnum `id' link_F r(F) link_p r(p)
end
program define lnktglm
    * lnktglm <id> <prediction> <link> <family>: link test after glm (non-robust)
    args id xbhat lk fam
    tempvar xbhat2
    gen double `xbhat2' = `xbhat'*`xbhat'
    quietly glm y `xbhat' `xbhat2', link(`lk') family(`fam') difficult iterate(100) ltolerance(1e-14) tolerance(1e-12)
    quietly test `xbhat2'
    pnum `id' link_chi2 r(chi2) link_p r(p)
end
program define evaluate
    * evaluate <id> <actual> <prediction>: MPE, RMSE, MAPE, R^2 and the Pearson correlation test
    args id a p
    tempvar pe spe ape yres
    quietly gen double `pe' = (`a'-`p')
    quietly summ `pe'
    local mpe = r(mean)
    quietly gen double `spe' = (`a'-`p')^2
    quietly summ `spe'
    local rmse = sqrt(r(mean))
    quietly gen double `ape' = abs(`a'-`p')
    quietly summ `ape'
    local mape = r(mean)
    quietly reg `a' `p'
    local r2 = e(r2)
    quietly gen double `yres' = `a'-`p'
    quietly reg `yres' `p'
    quietly test `p'
    pnum `id' mpe `mpe' rmse `rmse' mape `mape' r2 `r2' corp r(p)
end
program define hoslem
    * hoslem <id> <actual> <prediction>: modified Hosmer-Lemeshow test (10 groups, robust F)
    args id a p
    tempvar yres grp
    gen double `yres' = `a'-`p'
    sort `p'
    xtile `grp' = `p', nq(10)
    quietly tab `grp', gen(gr)
    quietly reg `yres' gr1-gr10, nocons robust
    pnum `id' hl_F e(F) hl_p Ftail(e(df_m),e(df_r),e(F))
    drop gr1-gr10
end
program define copas
    * copas <id>: regress y on the cross-validated prediction yfv, test slope = 1
    args id
    quietly regress y yfv
    quietly test yfv == 1
    pnum `id' copas_F r(F) copas_p r(p)
    evaluate `id' y yfv
end

* OLS on costs
reg y $xvars, robust
pex sec3_3_ols
predict double yhat, xb
lnkt sec12_1_ols y yhat
hoslem sec12_1_ols y yhat
evaluate sec12_1_ols y yhat
gen double yfv = 0
forvalues i = 1/$v {
    quietly reg y $xvars if idq ~= `i', vce(robust)
    quietly predict double yf
    quietly replace yfv = yf if idq == `i'
    quietly drop yf
}
copas sec12_2_ols
drop yhat yfv

* log costs, smearing by regression on the linear index
reg lny $xvars, robust
pex sec3_3_log
predict double yhat, xb
gen double expr = exp(lny-yhat)
quietly reg expr yhat
predict double exprhat
gen double yhatd = exp(yhat) * exprhat
lnkt sec12_1_log lny yhat
hoslem sec12_1_log y yhatd
evaluate sec12_1_log y yhatd
gen double yfv = 0
forvalues i = 1/$v {
    quietly reg lny $xvars if idq ~= `i', vce(robust)
    quietly predict double yf, xb
    gen double expvf = exp(lny-yf)
    quietly reg expvf yf
    quietly predict double expvfhat
    gen double yfd = exp(yf) * expvfhat
    quietly replace yfv = yfd if idq == `i'
    quietly drop yf expvf expvfhat yfd
}
copas sec12_2_log
drop yhat yhatd yfv expr exprhat

* square-root costs
reg sqrty $xvars, robust
pex sec3_3_sqrt
predict double yhat, xb
gen double rsqr = (sqrty-yhat)^2
quietly reg rsqr yhat
predict double rsqrhat
gen double yhatd = (yhat)^2 + rsqrhat
lnkt sec12_1_sqrt sqrty yhat
hoslem sec12_1_sqrt y yhatd
evaluate sec12_1_sqrt y yhatd
gen double yfv = 0
forvalues i = 1/$v {
    quietly reg sqrty $xvars if idq ~= `i', vce(robust)
    quietly predict double yf, xb
    gen double rsqrvf = (sqrty-yf)^2
    quietly reg rsqrvf yf
    quietly predict double rsqrvfhat
    gen double yfd = (yf)^2 + rsqrvfhat
    quietly replace yfv = yfd if idq == `i'
    quietly drop yf rsqrvf rsqrvfhat yfd
}
copas sec12_2_sqrt
drop yhat yhatd yfv rsqr rsqrhat

* exponential conditional mean, NLLS
gen one = 1
nl (y = exp({xb: $xvars one})), vce(robust) nolog
* nl names each coefficient as its own equation (/xb_age, ...): export them by hand
matrix b = e(b)
matrix V = e(V)
local eqs : coleq b
forvalues j = 1/`=colsof(b)' {
    local nm : word `j' of `eqs'
    local nm = subinstr("`nm'", "xb_", "", 1)
    if "`nm'" == "one" local nm _cons
    file write pfile "sec3_4_nls,`nm'," %21.0g (b[1,`j']) "," %21.0g (sqrt(V[`j',`j'])) _n
}
file write pfile "sec3_4_nls,_N," %21.0g (e(N)) "," _n
predict double yhat if e(sample)
lnkt sec12_1_nls lny yhat
hoslem sec12_1_nls y yhat
evaluate sec12_1_nls y yhat
gen double yfv = 0
forvalues i = 1/$v {
    quietly nl (y = exp({xb: $xvars one})) if idq ~= `i', vce(robust)
    quietly predict double yf
    quietly replace yfv = yf if idq == `i'
    quietly drop yf
}
copas sec12_2_nls
drop yhat yfv

* exponential conditional mean, Poisson pseudo-ML
poisson y $xvars, vce(robust) nolog
pex sec3_4_poisson
predict double yhat if e(sample)
lnkt sec12_1_poisson lny yhat
hoslem sec12_1_poisson y yhat
evaluate sec12_1_poisson y yhat
gen double yfv = 0
forvalues i = 1/$v {
    quietly poisson y $xvars if idq ~= `i', vce(robust)
    quietly predict double yf
    quietly replace yfv = yf if idq == `i'
    quietly drop yf
}
copas sec12_2_poisson
drop yhat yfv

* generalized linear models (tighter than the default tolerance, at which glm stops
* short of the maximum: _cons of the log-gamma model 8.374659 instead of 8.374660)
foreach m in "sqrtgamma|power 0.5|gamma" "loggamma|log|gamma" "lognormal|log|gaussian" "logpoisson|log|poisson" {
    tokenize "`m'", parse("|")
    local nm `1'
    local lk `3'
    local fam `5'
    glm y $xvars, link(`lk') family(`fam') vce(robust) nolog ltolerance(1e-14) tolerance(1e-12)
    pex sec3_5_`nm'
    predict double yhat if e(sample), mu
    predict double yh if e(sample), xb
    lnktglm sec12_1_`nm' yh "`lk'" `fam'
    hoslem sec12_1_`nm' y yhat
    evaluate sec12_1_`nm' y yhat
    gen double yfv = 0
    forvalues i = 1/$v {
        quietly glm y $xvars if idq ~= `i', link(`lk') family(`fam') vce(robust) nolog ltolerance(1e-14) tolerance(1e-12)
        quietly predict double yf
        quietly replace yfv = yf if idq == `i'
        quietly drop yf
    }
    copas sec12_2_`nm'
    drop yhat yh yfv
}

parity_close
