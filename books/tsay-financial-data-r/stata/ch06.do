* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 6 (ch06.do).
clear all
do ts_setup.do
do tsml.do
parity_open ch06

* 6.6 ordered probit of the price-change category (CAT, 4 January 2010)
import delimited using "$csv/taq-cat-t-jan042010.csv", clear asdouble
gen double vol = size/100
gen t = _n - 1
drop if t == 0
keep t vol
tempfile v
save `v'
import delimited using "$csv/taq-cat-cpch-jan042010.csv", clear asdouble
rename (v1 v2) (cpch pch)
gen t = _n
merge 1:1 t using `v', nogenerate keep(master match)
tsset t
gen y = cpch
gen double v2 = L2.vol
gen double cp1 = L.pch
gen double cp2 = L2.pch
gen double cp3 = L3.pch
forvalues k = 2/7 {
    gen y1_`k' = L.cpch == `k' if !missing(L.cpch)
    gen y2_`k' = L2.cpch == `k' if !missing(L2.cpch)
}
oprobit y v2 cp1 cp2 cp3 y1_2 y1_3 y1_4 y1_5 y1_6 y1_7 y2_2 y2_3 y2_4 y2_5 y2_6 y2_7 if t >= 4
pall sec6_6_oprobit

* 6.7 decomposition model: a price change, and its direction
gen double A = pch != 0
gen double D = sign(pch)
gen double Aim1 = L.A
gen double dim1 = L.D
logit A Aim1
pex sec6_7_logit_a
gen double di = D > 0 if A == 1
logit di dim1 if A == 1
pex sec6_7_logit_d

* size of the change: geometric with logit(p) = omega + beta S(t-1) (GeoSize.R),
* rises and falls; start values as GeoSize's (logit(1/(mean+1)), 1)
gen double S = abs(cpch - 4)
gen double Sim1 = L.S
foreach k in 1 -1 {
    local id = cond(`k' == 1, "sec6_7_geosize_pos", "sec6_7_geosize_neg")
    quietly summarize S if D == `k' & !missing(Sim1)
    local p0 = 1/(r(mean) + 1)
    mlexp (ln(invlogit({omega} + {beta}*Sim1)) + (S - 1)*ln(1 - invlogit({omega} + {beta}*Sim1))) if D == `k' & !missing(Sim1), from(omega=`=logit(`p0')' beta=1) $tight
    tsml_repost
    pex `id'
}

* 6.8 durations between trades, 9:30 to 16:00, 4-8 January 2010
import delimited using "$csv/taq-cat-t-jan04t082010.csv", clear asdouble
gen double sec = 3600*hour + 60*minute + second
keep if sec >= 3600*9 + 30*60 & sec <= 3600*16
gen double dt = sec - sec[_n-1]
keep if dt > 0 & !missing(dt)
gen double ldt = ln(dt)
gen double f1 = (sec - 3600*12)/(3600*6.5)
gen double f1sq = f1^2
regress ldt f1 f1sq
pex sec6_8_duration

* ACD models of the durations adjusted for the diurnal pattern (acd.R), by
* maximum likelihood in Mata from acd.R's start values (mean, 0.1/r, 0.8/s, 1)
predict double xb, xb
gen double adj = dt/exp(xb)
gen n = _n
quietly summarize adj
local m = r(mean)
tsml_fit acd_exp adj "`m' 0.1 0.8" "omega alpha1 beta1"
pex sec6_8_acd_exp
tsml_fit acd_wei adj "`m' 0.1 0.8 1" "omega alpha1 beta1 shape"
pex sec6_8_acd_weibull
tsml_fit acd12_wei adj "`m' 0.1 0.4 0.4 1" "omega alpha1 beta1 beta2 shape"
pex sec6_8_acd12_weibull
quietly summarize adj if n <= 1200
local m = r(mean)
tsml_fit acd_wei adj "`m' 0.1 0.8 1" "omega alpha1 beta1 shape" if n <= 1200
pex sec6_8_acd_sub
* standardised durations x / psi from t = 2 on, and their Ljung-Box tests
keep if n <= 1200
tsset n
gen double psi = `m'
replace psi = _b[omega] + _b[alpha1]*adj[_n-1] + _b[beta1]*psi[_n-1] in 2/l
gen double ep = adj/psi if n > 1
gen double ep2 = ep^2
quietly wntestq ep, lags(10)
local q10 = r(stat)
quietly wntestq ep, lags(20)
local q20 = r(stat)
quietly wntestq ep2, lags(10)
local s10 = r(stat)
quietly wntestq ep2, lags(20)
pnum sec6_8_acd_sub_lb Q10 `q10' Q20 `q20' Qsq10 `s10' Qsq20 r(stat)

parity_close
