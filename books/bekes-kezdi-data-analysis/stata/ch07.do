* Békés and Kézdi, Chapter 7 -- simple regression (ch07.do).
* After the authors' ch07-hotels-simple-reg.do and ch07-ols-simulation.do.
clear all
do bk_setup.do
parity_open ch07

use "$bk/hotels-vienna.dta", clear
keep if stars>=3 & stars<=4
keep if accommodation_type=="Hotel"
drop if price>600
tabulate city_actual
keep if city_actual=="Vienna"
tabstat price, s(mean sd min p50 p95 max n)
pstat ex7_1_price price, s(mean sd min p50 p95 max N)
pstat ex7_1_distance distance, s(mean sd min p50 max N)

generate dist_2groups = distance >= 2
pstat ex7_2_dist2 distance, s(mean sd min max N) by(dist_2groups)
pstat ex7_2_price2 price, s(mean sd min p25 p50 p75 max N) by(dist_2groups)
egen dist4groups = cut(distance), at(0 1 2 3 7)
replace dist4groups = dist4groups + 0.5
replace dist4groups = 5 if dist4groups==3.5
tabstat price, by(dist4groups) s(mean sd min p25 p50 p75 p95 max n)
pstat ex7_2_dist4 distance, s(min mean max p95 N) by(dist4groups)
pstat ex7_2_price4 price, s(mean sd min p25 p50 p75 p95 max N) by(dist4groups)
egen dist7groups = cut(distance), at(0(1)7)
pstat ex7_2_dist7 distance, s(min max N) by(dist7groups)
pstat ex7_2_price7 price, s(mean) by(dist7groups)
lowess price distance, bwidth(0.8) generate(price_lowess) nograph
pstat ex7_2_lowess price_lowess, s(mean sd min p25 p50 p75 max N)

regress price distance
pex ex7_3_reg
predict pred_price
predict e, resid
sort e hotel_id
list hotel_id distance price pred_price e if _n<=5
forvalues i = 1/5 {
    pnum ex7_3_deals e`i' e[`i']
}
forvalues i = 1/5 {
    pnum ex7_3_deals id`i' hotel_id[`i']
}
pstat ex7_3_resid e, s(sd min max)

* ---- OLS simulation (draws from bk_sim.py)
import delimited using "$bk/sim/ch07_ols.csv", clear asdouble
regress y x
pex ex7_4_sim
quietly summarize y
local my = r(mean)
quietly summarize x
pnum ex7_4_means meany `my' meanx r(mean)

parity_close
