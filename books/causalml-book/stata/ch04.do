* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module PM4 (ch04.do). Run ch04_dml.py first: it writes the designs and the
* fold labels (scikit-learn's KFold(shuffle=True, random_state=123)) to $sim.
clear all
do cml_setup.do
parity_open ch04

capture program drop xfit
program define xfit
    * xfit <newvar>, method(ols|rlasso|logit|mean) y(<var>) [x(<varlist>) cond(<if>)]
    * out-of-fold predictions over the folds in variable fold
    * method(mnls): minimum-norm least squares (mnls.ado), for the gun data's
    * rank-deficient designs
    syntax name(name=out), method(string) y(varname) [x(varlist) cond(string)]
    if "`method'" == "mnls" {
        mnls fit `out', y(`y') x(`x')
        exit
    }
    quietly summarize fold
    local K = r(max)
    quietly gen double `out' = .
    forvalues k = 1/`K' {
        capture drop xf_p
        if "`method'" == "ols" | "`method'" == "mean" {
            quietly regress `y' `x' if fold != `k' `cond'
            quietly predict double xf_p if fold == `k'
        }
        else if "`method'" == "rlasso" {
            quietly rlasso `y' `x' if fold != `k' `cond', robust lassopsi
            quietly predict double xf_p if fold == `k', xb lasso
        }
        else {
            quietly logit `y' `x' if fold != `k' `cond'
            quietly predict double xf_p if fold == `k', pr
        }
        quietly replace `out' = xf_p if fold == `k'
    }
    drop xf_p
end

capture program drop plr
program define plr, rclass
    * plr <ry> <rd>: partialling-out estimate and the book's standard error,
    * plus the root mean squared residuals and the share |rd| < 0.5
    tempvar a b c
    quietly gen double `a' = `1'*`2'
    quietly gen double `b' = `2'^2
    quietly summarize `a'
    local s1 = r(sum)
    quietly summarize `b'
    local th = `s1'/r(sum)
    local J = r(mean)
    local n = r(N)
    return scalar rmse_d = sqrt(r(mean))
    quietly gen double `c' = ((`1' - `th'*`2')*`2')^2
    quietly summarize `c'
    return scalar b = `th'
    return scalar se = sqrt(r(mean)/`J'^2/`n')
    quietly replace `c' = `1'^2
    quietly summarize `c'
    return scalar rmse_y = sqrt(r(mean))
    quietly replace `c' = abs(`2') < 0.5
    quietly summarize `c'
    return scalar acc_d = r(mean)
end

* 4.1 401(k): differences in means
import delimited using "$cm/401k.csv", clear asdouble
quietly summarize net_tfa if e401 == 1
local m1 = r(mean)
quietly summarize net_tfa if e401 == 0
local a = `m1' - r(mean)
quietly summarize net_tfa if p401 == 1
local m1 = r(mean)
quietly summarize net_tfa if p401 == 0
local b = `m1' - r(mean)
pnum sec4_1_diff e401 `a' p401 `b'

* PLR: rigorous lasso for the outcome; rigorous lasso (w*) or logit on the
* ten raw covariates (p*) for eligibility
import delimited using "$sim/ch04_401k.csv", clear asdouble
foreach spec in rlasso:w:rlasso rlasso:p:rlasso_logit {
    tokenize `spec', parse(":")
    capture drop yh dh ry rd
    xfit yh, method(rlasso) y(y) x(w*)
    if "`3'" == "w" xfit dh, method(rlasso) y(d) x(w*)
    else xfit dh, method(logit) y(d) x(p*)
    gen double ry = y - yh
    gen double rd = d - dh
    plr ry rd
    if "`3'" == "p" pest sec4_1_plr_`5' r(b) r(se) rmse_y r(rmse_y) rmse_d r(rmse_d) acc_d r(acc_d)
    else pest sec4_1_plr_`5' r(b) r(se) rmse_y r(rmse_y) rmse_d r(rmse_d)
}

* IRM (doubly robust score, propensities clipped to [0.01, 0.99])
drop yh dh ry rd
xfit y0, method(rlasso) y(y) x(w*) cond("& d == 0")
xfit y1, method(rlasso) y(y) x(w*) cond("& d == 1")
xfit ph, method(logit) y(d) x(p*)
quietly replace ph = min(max(ph, 0.01), 0.99)
gen double yh = cond(d == 1, y1, y0)
gen double dr = y1 - y0 + (y - yh)*(d/ph - (1 - d)/(1 - ph))
quietly summarize dr
local b = r(mean)
local se = sqrt(r(Var)*(r(N)-1)/r(N)/r(N))
gen double c = (y - yh)^2
quietly summarize c
local ry = sqrt(r(mean))
quietly replace c = (d - ph)^2
quietly summarize c
local rd = sqrt(r(mean))
quietly replace c = abs(d - ph) < 0.5
quietly summarize c
pest sec4_1_irm_rlasso_logit `b' `se' rmse_y `ry' rmse_d `rd' acc_d r(mean)

* 4.2 convergence hypothesis: naive OLS, DML with 10 folds
import delimited using "$sim/ch04_growth_folds.csv", clear
gen long row = _n
tempfile gf
save `gf'
import delimited using "$cm/GrowthData.csv", clear asdouble
drop v1
gen long row = _n
merge 1:1 row using `gf', nogenerate
ds outcome intercept gdpsh465 row fold, not
local W `r(varlist)'
regress outcome gdpsh465 `W'
pest sec4_2_naive _b[gdpsh465] _se[gdpsh465]

capture program drop dmlfinal
program define dmlfinal
    * dmlfinal <id>: final regression ry on rd with a constant (classical se)
    quietly regress ry rd
    local b = _b[rd]
    local se = _se[rd]
    tempvar c
    quietly gen double `c' = ry^2
    quietly summarize `c'
    local a = sqrt(r(mean))
    quietly replace `c' = rd^2
    quietly summarize `c'
    pest `1' `b' `se' rmse_y `a' rmse_d sqrt(r(mean))
end
foreach m in ols rlasso {
    capture drop yh dh ry rd
    xfit yh, method(`m') y(outcome) x(`W')
    xfit dh, method(`m') y(gdpsh465) x(`W')
    gen double ry = outcome - yh
    gen double rd = gdpsh465 - dh
    dmlfinal sec4_2_`m'
}

* 4.3 gun ownership and homicides
import delimited using "$sim/ch04_gun_folds.csv", clear
gen long row = _n
save `gf', replace
import delimited using "$sim/ch04_gun.csv", clear asdouble
gen long row = _n
merge 1:1 row using `gf', nogenerate
drop row
unab all : _all
local drop fold
local all : list all - drop
local p0 : list posof "logghomr0" in all
local base
local controls
forvalues j = 4/`=`p0'-1' {
    local base `base' `: word `j' of `all''
    if `j' > 4 local controls `controls' `: word `j' of `all''
}
local means `base'
foreach v of local controls {
    local means `means' `v'j `v't
}
local drop logghomr logfssl
local rest : list all - drop

regress logghomr logfssl, vce(hc3)
pest sec4_3_lm0 _b[logfssl] _se[logfssl]
* The next three designs have columns that are collinear only up to rounding.
* regress drops some of them, and the coefficient depends on which ones:
*   regress logghomr `base', vce(hc3)            .3107689 (.0727625)
*   regress logghomr `means', vce(hc3)           .1576122 (.0657325)
*   regress logghomr logfssl `rest', vce(hc3)    .1788320 (.0648066)
* The reference is the notebook's estimator instead, the pseudo-inverse.
mnls hc3 logghomr `base'
pest sec4_3_lmC r(b) r(se)
mnls hc3 logghomr `means'
pest sec4_3_lmM r(b) r(se)
mnls hc3 logghomr logfssl `rest'
pest sec4_3_lmA r(b) r(se)

local drop logfssl
local mcontrols : list means - drop
foreach s in none basic all {
    capture drop yh dh ry rd
    if "`s'" == "none" {
        xfit yh, method(mean) y(logghomr)
        xfit dh, method(mean) y(logfssl)
    }
    else {
        local x = cond("`s'" == "basic", "`controls'", "`mcontrols'")
        xfit yh, method(mnls) y(logghomr) x(`x')
        xfit dh, method(mnls) y(logfssl) x(`x')
    }
    gen double ry = logghomr - yh
    gen double rd = logfssl - dh
    dmlfinal sec4_3_dml_`s'
}

parity_close
