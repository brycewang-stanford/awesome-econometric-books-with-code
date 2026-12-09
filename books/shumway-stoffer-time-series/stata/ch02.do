* Shumway and Stoffer (5e), Chapter 2 -- regression and exploratory data
* analysis (ch02.do). Example 2.11's noise is a NumPy draw written by
* ch02_regression_eda.py (run it first).
clear all
do ss_setup.do
parity_open ch02

capture program drop pbookic
program define pbookic
    * the book's (AIC, BIC)/n - log(2 pi), with R's k + 1 parameters
    args id
    local k = e(df_m) + 2
    local n = e(N)
    pnum `id' ll e(ll) aic (-2*e(ll)+2*`k')/`n'-log(2*_pi) bic (-2*e(ll)+log(`n')*`k')/`n'-log(2*_pi)
end
capture program drop pvif
program define pvif
    args id
    quietly estat vif
    * estat vif sorts by VIF; r(vif_j) and r(name_j) give the variables
    local vars : colnames e(b)
    local j = 0
    foreach v of local vars {
        if "`v'" == "_cons" continue
        local ++j
        forvalues i = 1/`=e(df_m)' {
            if "`r(name_`i')'" == "`v'" file write pfile "`id',vif`j'," %21.0g (r(vif_`i')) ",0" _n
        }
    }
end

* Example 2.1
ssload chicken
regress chicken time
pex ex2_1
predict double detr, residuals
gen dch = D.chicken
pacf ex2_6_level chicken 24
pacf ex2_6_detrended detr 24
preserve
drop in 1
pacf ex2_6_diff dch 24
restore

* Examples 2.2 and 2.3
ssload mort
gen tempr2 = tempr^2
summarize tempr, meanonly
gen temp = tempr - r(mean)
gen temp2 = temp^2
regress cmort time tempr tempr2 part
pex ex2_2_raw
pvif ex2_2_raw_vif
regress cmort time temp temp2 part
pex ex2_2
pvif ex2_2_vif
pnum ex2_2_anova mss e(mss) rss e(rss) F e(F)
pbookic ex2_2_ic
regress cmort time temp temp2 part co
pex ex2_3
pvif ex2_3_vif
pbookic ex2_3_ic

* Example 2.4
ssload lynx
regress Lynx L.Lynx c.L.Lynx#c.L.Hare
pex ex2_4

* Example 2.7
ssload gtemp_land
gen dg = D.gtemp_land
summarize dg if time <= 1979, meanonly
local before = r(mean)
summarize dg if time >= 1981, meanonly
pnum ex2_7 before `before' since r(mean)
drop in 1
replace t = _n
tsset t
pacf ex2_7_acf dg 20

* Example 2.10
ssload soirec
gen D = soi >= 0
regress rec L6.soi L6.D c.L6.soi#c.L6.D
pex ex2_10

* Examples 2.11 and 2.12
import delimited using "$sim/ex2_11.csv", clear asdouble
gen x = 2*cos(2*_pi*(t+15)/50) + w
gen z1 = cos(2*_pi*t/50)
gen z2 = sin(2*_pi*t/50)
regress x z1 z2, noconstant
pex ex2_11
nl (x = {A}*cos(2*_pi*{omega}*t + {phi})), initial(A 10 omega `=1/55' phi 0) eps(1e-12)
pall ex2_12

* Example 2.13 -- symmetric 13-term moving average of the SOI (ENSO)
ssload ENSO
tssmooth ma double ensof = ENSO, weights(0.5 1 1 1 1 1 <1> 1 1 1 1 1 0.5)
forvalues i = 7/`=_N-6' {
    file write pfile "ex2_13,f`=`i'-6'," %21.0g (ensof[`i']) ",0" _n
}

* Example 2.14 -- normal kernel smoother; ksmooth's bandwidth 1 is a
* standard deviation of 0.3706506 years
lpoly ENSO time, degree(0) kernel(gaussian) bwidth(0.3706506) at(time) generate(ks) nograph
forvalues i = 1/`=_N' {
    file write pfile "ex2_14,k`i'," %21.0g (ks[`i']) ",0" _n
}

* Example 2.17: trend = centred 2x4 moving average, seasonal = quarter means
ssload hor
keep if time >= 2002
replace t = _n
tsset t
gen tr = (L2.hor + 2*L.hor + 2*hor + 2*F.hor + F2.hor)/8
gen q = mod(t - 1, 4) + 1
gen dt = hor - tr
forvalues j = 1/4 {
    summarize dt if q == `j', meanonly
    local s`j' = r(mean)
}
local sbar = (`s1' + `s2' + `s3' + `s4')/4
pnum ex2_17_seasonal s1 `s1'-`sbar' s2 `s2'-`sbar' s3 `s3'-`sbar' s4 `s4'-`sbar'
local j = 0
forvalues i = 1/`=_N' {
    if !missing(tr[`i']) {
        local ++j
        file write pfile "ex2_17_trend,tr`j'," %21.0g (tr[`i']) ",0" _n
    }
}

parity_close
