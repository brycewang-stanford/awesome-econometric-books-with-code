* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module AC2 (ch10.do). Run ch10_dml_iv.py first: it writes the designs, the
* fold labels and the weak-instrument draws to $sim.
clear all
do cml_setup.do
parity_open ch10

capture program drop xfit
program define xfit
    * xfit <newvar>, method(ols|rlasso|rlassopost|logit) y(<var>) x(<varlist>) [cond(<if>)]
    * out-of-fold predictions over the folds in variable fold
    syntax name(name=out), method(string) y(varname) x(varlist) [cond(string)]
    quietly summarize fold
    local K = r(max)
    quietly gen double `out' = .
    forvalues k = 1/`K' {
        capture drop xf_p
        if "`method'" == "rlasso" {
            quietly rlasso `y' `x' if fold != `k' `cond', robust lassopsi
            quietly predict double xf_p if fold == `k', xb lasso
        }
        else if "`method'" == "rlassopost" {
            quietly rlasso `y' `x' if fold != `k' `cond', robust
            quietly predict double xf_p if fold == `k', xb ols
        }
        else {
            quietly logit `y' `x' if fold != `k' `cond'
            quietly predict double xf_p if fold == `k', pr
        }
        quietly replace `out' = xf_p if fold == `k'
    }
    drop xf_p
end

capture program drop pliv
program define pliv, rclass
    * pliv <ry> <rd> <rz>: the partially linear IV estimate and its standard error
    tempvar a b c
    quietly gen double `a' = `1'*`3'
    quietly gen double `b' = `2'*`3'
    quietly summarize `a'
    local s1 = r(mean)
    quietly summarize `b'
    local s2 = r(mean)
    local n = r(N)
    local th = `s1'/`s2'
    quietly gen double `c' = ((`1' - `th'*`2')*`3')^2
    quietly summarize `c'
    return scalar b = `th'
    return scalar se = sqrt(r(mean)/(`s2')^2/`n')
    foreach v in 1 2 3 {
        quietly replace `c' = ``v''^2
        quietly summarize `c'
        return scalar rmse`v' = sqrt(r(mean))
        quietly replace `c' = abs(``v'') < .5
        quietly summarize `c'
        return scalar acc`v' = r(mean)
    }
end

capture program drop arset
program define arset, rclass
    * arset <ry> <rd> <rz> <from> <step> <count>: the DML Anderson-Rubin set on a grid
    args ry rd rz from step count
    tempvar t
    quietly gen double `t' = .
    local crit = invchi2(1, .95)
    local lb = .
    local ub = .
    forvalues i = 0/`=`count' - 1' {
        local g = `from' + `i'*`step'
        quietly replace `t' = (`ry' - `g'*`rd')*`rz'
        quietly summarize `t'
        local stat = r(N)*r(mean)^2/(r(Var)*(r(N) - 1)/r(N))
        if `stat' < `crit' {
            if `lb' == . local lb = `g'
            local ub = `g'
        }
    }
    return scalar lb = `lb'
    return scalar ub = `ub'
end

* 10.1 AJR: rigorous post-lasso for y, d and z, five folds
import delimited using "$sim/ch10_ajr.csv", clear asdouble
foreach v in y d z {
    xfit h`v', method(rlassopost) y(`v') x(x*)
    gen double r`v' = `v' - h`v'
}
pliv ry rd rz
pest sec10_1_pliv_rlasso r(b) r(se) rmse_y r(rmse1) rmse_z r(rmse3) rmse_d r(rmse2)
regress rd rz, vce(hc3)
pex sec10_1_first_stage
arset ry rd rz -2 0.01 400
pnum sec10_1_ar lb r(lb) ub r(ub)

* 10.2 401(k): rigorous lasso (w*) or logit on the raw covariates (p*), three folds
import delimited using "$sim/ch10_401k.csv", clear asdouble
xfit hy, method(rlasso) y(y) x(w*)
gen double ry = y - hy
foreach m in rlasso logit {
    capture drop hd hz rd rz
    if "`m'" == "rlasso" {
        xfit hd, method(rlasso) y(d) x(w*)
        xfit hz, method(rlasso) y(z) x(w*)
    }
    else {
        xfit hd, method(logit) y(d) x(p*)
        xfit hz, method(logit) y(z) x(p*)
    }
    gen double rd = d - hd
    gen double rz = z - hz
    pliv ry rd rz
    local id = cond("`m'" == "rlasso", "rlasso", "rlasso_logit")
    pest sec10_2_pliv_`id' r(b) r(se) rmse_y r(rmse1) rmse_d r(rmse2) rmse_z r(rmse3) ///
        acc_d r(acc2) acc_z r(acc3)
}
* robust region on np.linspace(0, 20000, 10000) and the first-stage t (HC0, no constant)
arset ry rd rz 0 `=20000/9999' 10000
local lb = r(lb)
local ub = r(ub)
regress rd rz, noconstant vce(robust)
local t = abs(_b[rz]/(_se[rz]*sqrt((e(N) - 1)/e(N))))
pnum sec10_2_robust lb `lb' ub `ub' first_stage_t `t'

* interactive IV model; D = 0 whenever Z = 0
xfit y0, method(rlasso) y(y) x(w*) cond("& z == 0")
xfit y1, method(rlasso) y(y) x(w*) cond("& z == 1")
xfit d1, method(logit) y(d) x(p*) cond("& z == 1")
gen double d0 = 0
xfit pz, method(logit) y(z) x(p*)
quietly replace pz = min(max(pz, 0.01), 0.99)
gen double yh = cond(z == 1, y1, y0)
gen double dh = cond(z == 1, d1, d0)
gen double hzw = z/pz - (1 - z)/(1 - pz)
gen double drz = y1 - y0 + (y - yh)*hzw
gen double drd = d1 - d0 + (d - dh)*hzw
quietly summarize drz
local m1 = r(mean)
quietly summarize drd
local m2 = r(mean)
local th = `m1'/`m2'
gen double psi2 = (drz - `th'*drd)^2
quietly summarize psi2
local se = sqrt(r(mean)/(`m2')^2/r(N))
foreach v in y d z {
    capture drop e2
    if "`v'" == "z" gen double e2 = (z - pz)^2
    else gen double e2 = (`v' - `v'h)^2
    quietly summarize e2
    local r`v' = sqrt(r(mean))
}
pest sec10_2_iivm `th' `se' rmse_y `ry' rmse_d `rd' rmse_z `rz'

* 10.3 weak instruments: one draw, then 10,000
import delimited using "$sim/ch10_weak_one.csv", clear asdouble
regress d z
pex sec10_3_first_stage
ivregress 2sls y (d = z), small
pex sec10_3_iv

import delimited using "$sim/ch10_weak_reps.csv", clear asdouble
gen long rep = ceil(_n/100)
gen double d = 0.1*z + u
gen double y = d + u
gen double zy = z*y
gen double zd = z*d
collapse (sum) zy zd, by(rep)
gen double iv = zy/zd
gen byte rej = abs(iv - 1)/sqrt(1/(0.1^2)/100) > 1.96
quietly summarize rej
local rf = r(mean)
quietly summarize iv, detail
pnum sec10_3_mc rejection_frequency `rf' median_bias r(p50)-1

parity_close
