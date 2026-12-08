* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 3 -- regression and exploratory data analysis (ch03.do).
* The simulated noise is written by ch03_regression.py (run it first).
clear all
do tsda_setup.do
parity_open ch03

capture program drop panova
program define panova
    args id
    pnum `id' mss e(mss) rss e(rss) F e(F)
end

* Example 3.1 -- linear trend of salmon prices
tsload salmon
regress salmon time
pex ex3_1
predict double u, residuals
pacf ex3_12_detrended u 48
generate double d = D.salmon
preserve
keep if !missing(d)
replace t = _n
tsset t
pacf ex3_12_diff d 48
restore

* R^2 after eq. 3.3
import delimited using "$sim/sec3_1.csv", clear asdouble
generate double x1 = t + w
generate double x3 = t + 3*w
quietly regress x1 t
local r1 = e(r2)
quietly regress x3 t
pnum sec3_1_r2 r2_w `r1' r2_3w e(r2)

* Example 3.2 -- unemployment
tsload econ5
regress unemp time gnp consum govinv prinv
pex ex3_2
pvif ex3_2_vif
regress unemp gnp consum govinv prinv
pex ex3_2_notrend
pvif ex3_2_notrend_vif
preserve
foreach v in unemp gnp consum govinv prinv {
    generate double l`v' = ln(`v')
    replace `v' = D.l`v'
}
drop in 1
regress unemp gnp consum govinv prinv
pex ex3_2_growth
pvif ex3_2_growth_vif
quietly regress gnp consum govinv prinv
predict double gnpp, residuals
regress unemp gnpp consum govinv prinv
pex ex3_2_gnpp
pvif ex3_2_gnpp_vif
predict double res, residuals
replace t = _n
tsset t
pacf ex3_2_acf res 23
restore

* Examples 3.6 and 3.7 -- mortality, temperature and particulates
tsload mort
generate double tempr2 = tempr^2
regress cmort time tempr tempr2 part
pex ex3_6
pvif ex3_6_vif
panova ex3_6_anova
regress cmort time tempr tempr2 part co
pex ex3_7_co
pvif ex3_7_co_vif
quietly regress co part
predict double cop, residuals
quietly summarize tempr
generate double temp = tempr - r(mean)
generate double temp2 = temp^2
regress cmort time temp temp2 part cop
pex ex3_7
pvif ex3_7_vif

* Example 3.8 -- predator-prey regression
tsload lynx
generate double L1 = L.Lynx
generate double L1H1 = L.Lynx * L.Hare
keep if !missing(L1)
replace t = _n
tsset t
regress Lynx L1 L1H1
pex ex3_8
predict double u, residuals
pacf ex3_8_acf u 20

* Example 3.13 -- drift of global land temperature
tsload gtemp_land
generate double d = D.gtemp_land
quietly summarize d if time <= 1979
local before = r(mean)
quietly summarize d if time >= 1980
pnum ex3_13 before `before' after r(mean)
keep if !missing(d)
replace t = _n
tsset t
pacf ex3_13_acf d 24

* Examples 3.16 and 3.17 -- sinusoids by linear and nonlinear regression
simload ex3_16
generate double x = 2*cos(2*_pi*t/50 + .6*_pi) + w
generate double z1 = cos(2*_pi*t/50)
generate double z2 = sin(2*_pi*t/50)
regress x z1 z2, noconstant
pex ex3_16
replace x = 2*cos(2*_pi*(t+15)/50) + w
nl (x = {A}*cos(2*_pi*{omega}*t + {phi})), initial(A 10 omega `=1/55' phi 0) eps(1e-12)
pall ex3_17

* Example 3.18 -- symmetric 13-term moving average of the SOI
tsload soirec
tssmooth ma soif = soi, weights(0.5 1 1 1 1 1 <1> 1 1 1 1 1 0.5)
forvalues i = 7/447 {
    file write pfile "ex3_18,f`=`i'-6'," %21.0g (soif[`i']) ",0" _n
}

* Example 3.19 -- normal kernel smoother; ksmooth's bandwidth 1 is a
* standard deviation of 0.3706506 years
lpoly soi time, degree(0) kernel(gaussian) bwidth(0.3706506) at(time) generate(ks) nograph
forvalues i = 1/`=_N' {
    file write pfile "ex3_19,k`i'," %21.0g (ks[`i']) ",0" _n
}

parity_close
