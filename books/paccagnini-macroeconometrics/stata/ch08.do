* Paccagnini, Macroeconometrics, Chapter 8 --
* empirical_example_high_dimensionality.py: principal-component factors of
* FRED-MD, VAR(12) and FAVAR(12) responses to a 25bp funds-rate shock,
* recursive one-month-ahead forecasts of the funds rate.
clear all
do pa_setup.do
parity_open ch08
capture erase ch08_irf.irf

import delimited using "$pa/md_tcode.csv", clear asdouble
mkmat tcode, matrix(TC)
import delimited using "$pa/md.csv", clear asdouble
tsset t, monthly
unab all : _all
local tv t
local all : list all - tv
local k = 0
foreach v of local all {
    local ++k
    local c = TC[`k', 1]
    quietly generate double z_`v' = .
    if `c' == 1 quietly replace z_`v' = `v'
    if `c' == 2 quietly replace z_`v' = D.`v'
    if `c' == 3 quietly replace z_`v' = D2.`v'
    if `c' == 4 quietly replace z_`v' = ln(max(`v', 1e-6)) if !missing(`v')
    if `c' == 5 quietly replace z_`v' = ln(max(`v', 1e-6)) - ln(max(L.`v', 1e-6)) if !missing(`v', L.`v')
    if `c' == 6 quietly replace z_`v' = ln(max(`v', 1e-6)) - 2*ln(max(L.`v', 1e-6)) + ln(max(L2.`v', 1e-6)) if !missing(`v', L.`v', L2.`v')
    if `c' == 7 quietly replace z_`v' = (`v'/L.`v' - 1) - (L.`v'/L2.`v' - 1)
    drop `v'
    rename z_`v' `v'
}
tempfile md
save `md'

local VV indpro cpiaucsl fedfunds
local UP INDPRO CPIAUCSL FEDFUNDS
foreach s in "pre 24 299" "gm 300 575" "full 24 575" {
    gettoken tag s : s
    gettoken a s : s
    local b = `s'
    use `md', clear
    keep if inrange(t, `a', `b')
    * drop series with 10% or more missing in the sample
    foreach v of local all {
        quietly count if missing(`v')
        if r(N)/_N >= 0.10 drop `v'
    }
    unab keep : _all
    local ex t fedfunds
    local panel : list keep - ex
    egen byte nm = rowmiss(`panel')
    keep if nm == 0
    local N : word count `panel'
    quietly pca `panel'
    matrix L = e(L)
    matrix Ev = e(Ev)
    * scores of the standardised panel (divisor n), as StandardScaler + PCA
    mata: Z = st_data(., "`panel'"); n = rows(Z); mu = mean(Z); s0 = sqrt(mean((Z :- mu):^2))
    mata: Z = (Z :- mu) :/ s0; F = Z * st_matrix("L")[., 1..5]
    mata: st_matrix("S0", s0); st_matrix("LL", st_matrix("L")[., 1..5])
    forvalues j = 1/5 {
        quietly generate double f`j' = .
    }
    mata: st_store(., ("f1", "f2", "f3", "f4", "f5"), F)
    keep if !missing(indpro, cpiaucsl, fedfunds)
    generate tt = _n
    tsset tt
    pnum ex8_1_`tag'_panel T _N N `N'
    forvalues j = 1/5 {
        pnum ex8_1_`tag'_panel evr`j' Ev[1,`j']/`N'
    }
    var `VV', lags(1/12)
    irf create v_`tag', set(ch08_irf) step(47) replace
    var f1 f2 f3 f4 f5 fedfunds, lags(1/12)
    irf create f_`tag', set(ch08_irf) step(47) replace
    local ip : list posof "indpro" in panel
    local cp : list posof "cpiaucsl" in panel
    matrix MAP = (LL[`ip', 1..5] * S0[1, `ip'] \ LL[`cp', 1..5] * S0[1, `cp'])
    if "`tag'" == "full" save ch08_full, replace

    preserve
    use ch08_irf.irf, clear
    keep if impulse == "fedfunds"
    sort irfname response step
    foreach m in v f {
        quietly summarize oirf if irfname == "`m'_`tag'" & response == "fedfunds" & step == 0
        local k = 0.25 / r(mean)
        local kind = cond("`m'" == "v", "var", "favar")
        if "`m'" == "v" {
            local j = 0
            foreach r of local VV {
                local ++j
                local R : word `j' of `UP'
                forvalues h = 0/47 {
                    quietly summarize oirf if irfname == "v_`tag'" & response == "`r'" & step == `h'
                    pnum ex8_2_`tag'_var_`R' h`h' r(mean)*`k'
                }
            }
        }
        else {
            mata: R = J(48, 5, .)
            forvalues j = 1/5 {
                forvalues h = 0/47 {
                    quietly summarize oirf if irfname == "f_`tag'" & response == "f`j'" & step == `h'
                    mata: R[`h'+1, `j'] = `=r(mean)*`k''
                }
            }
            mata: M = R * st_matrix("MAP")'
            forvalues h = 0/47 {
                mata: st_numscalar("x1", M[`h'+1, 1]); st_numscalar("x2", M[`h'+1, 2])
                pnum ex8_3_`tag'_favar_INDPRO h`h' x1
            }
            forvalues h = 0/47 {
                mata: st_numscalar("x2", M[`h'+1, 2])
                pnum ex8_3_`tag'_favar_CPIAUCSL h`h' x2
            }
            forvalues h = 0/47 {
                quietly summarize oirf if irfname == "f_`tag'" & response == "fedfunds" & step == `h'
                pnum ex8_3_`tag'_favar_FEDFUNDS h`h' r(mean)*`k'
            }
        }
    }
    restore
}

* recursive one-month-ahead forecasts, full sample
use ch08_full, clear
local T = _N
quietly generate double fv = .
quietly generate double ff = .
forvalues t = 120/`=`T'-2' {
    quietly var `VV' in 1/`t', lags(1/12)
    quietly fcast compute v_, step(1) replace
    quietly replace fv = v_fedfunds[`t'+1] in `=`t'+1'
    quietly var f1 f2 f3 f4 f5 fedfunds in 1/`t', lags(1/12)
    quietly fcast compute w_, step(1) replace
    quietly replace ff = w_fedfunds[`t'+1] in `=`t'+1'
}
generate double rw = L.fedfunds
keep in 121/`=`T'-1'
mata:
    a = st_data(., "fedfunds"); F = st_data(., "rw fv ff")
    nm = ("RW", "VAR", "FAVAR")
    st_numscalar("x", rows(a)); stata("pnum ex8_4_forecast n x")
    for (m = 1; m <= 3; m++) {
        e = a - F[., m]
        st_numscalar("x", sqrt(mean(e:^2))); stata("pnum ex8_4_forecast RMSE_" + nm[m] + " x")
        st_numscalar("x", mean(abs(e))); stata("pnum ex8_4_forecast MAE_" + nm[m] + " x")
    }
    pr = (1, 2 \ 1, 3 \ 2, 3)
    tg = ("cw_var_rw", "cw_favar_rw", "cw_favar_var")
    for (q = 1; q <= 3; q++) {
        fb = F[., pr[q, 1]]; fm = F[., pr[q, 2]]
        c = (a - fb):^2 - ((a - fm):^2 - (fb - fm):^2)
        st_numscalar("x", mean(c) / (sqrt(variance(c)) / sqrt(rows(c))))
        stata("pnum ex8_4_forecast " + tg[q] + " x")
    }
end
erase ch08_irf.irf
erase ch08_full.dta
parity_close
