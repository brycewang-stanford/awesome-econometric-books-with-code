* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 6 (ch06.do).
clear all
do ts_setup.do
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

parity_close
