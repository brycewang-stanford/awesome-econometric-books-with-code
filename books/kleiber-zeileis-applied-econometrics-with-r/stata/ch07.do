* Kleiber and Zeileis, Chapter 7 -- programming your own analysis (ch07.do).
* The simulated series and the bootstrap resamples are drawn by
* ch07_programming.py and read here from the data cache.
clear all
do kz_setup.do
parity_open ch07

* 7.1 Simulations: DW statistic and Breusch-Godfrey test, 48 cells x 100 reps
kzload ch07_power_draws
sort cell rep t
tempfile draws
save `draws'
local models t t t t t t t t t t t t t t t t t t t t t t t t d d d d d d d d d d d d d d d d d d d d d d d d
forvalues c = 1/48 {
    local nobs = word("15 30 50", mod(floor((`c'-1)/8), 3) + 1)
    local corr = word("0 20 40 60 80 90 95 99", mod(`c'-1, 8) + 1)
    local m = word("`models'", `c')
    * one cell at a time: estat works on the whole data set in memory
    use `draws' if cell == `c', clear
    gen long gid = _n
    quietly tsset gid
    local pos 1
    local rej 0
    local sbg 0
    local sdw 0
    forvalues r = 1/100 {
        local last = `pos' + `nobs' - 1
        quietly regress y x in `pos'/`last'
        * the first lagged residual lies outside the sample and is set to 0
        quietly estat bgodfrey, lags(1)
        local bg = el(r(chi2), 1, 1)
        local sbg = `sbg' + `bg'
        local rej = `rej' + (el(r(p), 1, 1) < 0.05)
        quietly estat dwatson
        local sdw = `sdw' + r(dw)
        local pos = `last' + 1
    }
    local name = "`m'`nobs'_r" + string(`corr', "%03.0f")
    file write pfile "sec7_1_bg_power,`name'," %21.0g (`rej'/100) ",0" _n
    file write pfile "sec7_1_bg_mean,`name'," %21.0g (`sbg'/100) ",0" _n
    file write pfile "sec7_1_dw_mean,`name'," %21.0g (`sdw'/100) ",0" _n
    assert `pos' == _N + 1
}

* 7.2 Bootstrapping the journals regression on the resamples of sp.bootstrap
import delimited using "$kz/ch07_boot_counts.csv", clear varnames(1)
tempfile counts
save `counts'
kzload Journals
gen obs = _n - 1
merge 1:1 obs using `counts', assert(match) nogenerate
gen double ls = ln(subs)
gen double lc = ln(price/citations)
regress ls lc
scalar t0c = _b[_cons]
scalar t0s = _b[lc]
scalar tq = invttail(e(df_r), 0.025)
scalar tlo = _b[lc] - tq*_se[lc]
scalar thi = _b[lc] + tq*_se[lc]
frame create boot double(bc bs)
forvalues b = 1/999 {
    quietly regress ls lc [fweight = c`b']
    frame post boot (_b[_cons]) (_b[lc])
}
frame change boot
quietly summarize bc
scalar bias_c = r(mean) - t0c
scalar se_c = r(sd)
quietly summarize bs
scalar bias_s = r(mean) - t0s
scalar se_s = r(sd)
sort bs
pnum sec7_2_boot bias_cons bias_c bias_slope bias_s se_cons se_c se_slope se_s
pnum sec7_2_boot_ci basic_lo 2*t0s-bs[975] basic_hi 2*t0s-bs[25] t_lo tlo t_hi thi
frame change default

* 7.3 Maximum likelihood: the Zellner-Revankar production function
kzload Equipment
gen double Yv = valueadded/firms
gen double lY = ln(Yv)
gen double lK = ln(capital/firms)
gen double lL = ln(labor/firms)
regress lY lK lL
scalar s20 = e(rss)/e(N)
matrix b0 = (_b[lK], _b[lL], _b[_cons], 0, s20)
capture program drop kzzr
program define kzzr
    args lnf xb theta s2
    quietly replace `lnf' = ln(1 + `theta'*Yv) - ln(Yv) + lnnormalden(lY + `theta'*Yv, `xb', sqrt(`s2'))
end
ml model lf kzzr (xb: lY = lK lL) /theta /sigma2
ml init b0, copy
ml maximize, difficult
pterm sec7_3_zr beta1 [xb]_b[_cons] [xb]_se[_cons]
pterm sec7_3_zr beta2 [xb]_b[lK] [xb]_se[lK]
pterm sec7_3_zr beta3 [xb]_b[lL] [xb]_se[lL]
pterm sec7_3_zr theta _b[/theta] _se[/theta]
pterm sec7_3_zr sigma2 _b[/sigma2] _se[/sigma2]
file write pfile "sec7_3_zr,_N," %21.0g (e(N)) "," _n
psc sec7_3_zr_ll e(ll)

parity_close
