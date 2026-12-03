* Békés and Kézdi, Chapter 8 -- complicated patterns and messy data (ch08.do).
* After the authors' ch08-hotels-nonlinear-reg.do, ch08-life-expectancy-income.do
* and ch08-hotels-measeerror.do.
clear all
do bk_setup.do
parity_open ch08

program define vienna_hotels
    use "$bk/hotels-vienna.dta", clear
    keep if stars>=3 & stars<=4
    keep if accommodation_type=="Hotel"
    drop if price>600
    keep if city_actual=="Vienna"
end

* ---- 8.1 hotels: logs
vienna_hotels
generate lnprice = ln(price)
quietly count if distance==0
pnum ex8_1_n N _N zero r(N)
generate lndistance = ln(distance)
replace lndistance = ln(distance+0.05) if distance==0
regress price distance, r
pex ex8_1_level_level
regress lnprice distance, r
pex ex8_1_log_level
reg price lndistance, r
pex ex8_1_level_log
regress lnprice lndistance
pex ex8_1_log_log

* ---- 8.2 life expectancy and income
use "$bk/worldbank-lifeexpectancy.dta", clear
keep if year == 2017
local n = _N
quietly count if gdppc != . & lifeexp != .
local c = r(N)
quietly summarize population if gdppc != . & lifeexp != .
pnum ex8_2_sample N `n' complete `c' incomplete `n'-`c' pop_complete r(mean)
keep if gdppc != . & lifeexp != .
sort countryname
generate gdptotal = gdppc * population
generate lngdptot = ln(gdptotal)
generate lngdppc = ln(gdppc)
tabstat lifeexp gdppc gdptotal lngdptot lngdppc, statistics(mean sd min median max n) columns(statistics)
foreach v in lifeexp gdppc gdptotal lngdptot lngdppc {
    quietly summarize `v', detail
    pnum ex8_2_tabstat mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) p50_`v' r(p50) max_`v' r(max) N_`v' r(N)
}
regress lifeexp gdppc
pex ex8_2_level
regress lifeexp lngdppc
pex ex8_2_log
predict resid, residual
quietly count if resid < -12
local b = r(N)
quietly count if resid > 7
local a = r(N)
quietly summarize resid if countrycode == "USA"
local usa = r(mean)
quietly summarize resid if countrycode == "JPN"
pnum ex8_2_resid below_m12 `b' above_7 `a' usa `usa' jpn r(mean)
regress lifeexp gdptotal
pex ex8_2_total
regress lifeexp lngdptot
pex ex8_2_lntotal
mkspline lngdppc_low 3.9 lngdppc_high = lngdppc
regress lifeexp lngdppc_*
pex ex8_2_spline
predict resid_spline, residual
generate lngdppc_sq = lngdppc^2
regress lifeexp lngdppc lngdppc_sq
pex ex8_2_quad
regress lifeexp lngdppc_sq
pex ex8_2_sq_only
predict resid_quad, residual
quietly count if resid_spline < -12
local sb = r(N)
quietly count if resid_spline > 6.5
local sa = r(N)
quietly count if resid_quad < -12
local qb = r(N)
quietly count if resid_quad > 7.5
pnum ex8_2_resid2 spline_below `sb' spline_above `sa' quad_below `qb' quad_above r(N)
regress lifeexp lngdppc [weight=population]
pex ex8_2_weighted

* ---- 8.3 measurement error
vienna_hotels
generate lnprice = ln(price)
summarize rating_count, d
pstat ex8_3_count rating_count, s(N mean sd p25 p50 p75 max)
local g1 "rating_count <100"
local g2 "rating_count >=100 & rating_count <200"
local g3 "rating_count >=200"
forvalues g = 1/3 {
    foreach v in rating_count rating {
        quietly summarize `v' if `g`g''
        pnum ex8_3_groups N_`v'_`g' r(N) mean_`v'_`g' r(mean) sd_`v'_`g' r(sd)
    }
}
regress lnprice rating if `g1'
pex ex8_3_noisy
regress lnprice rating if `g2'
pex ex8_3_mid
regress lnprice rating if `g3'
pex ex8_3_precise

parity_close
