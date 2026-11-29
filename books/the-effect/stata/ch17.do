* The Effect (2e), Chapter 17: event studies -- Stata reference run of the
* chapter's code (graphs left out). The group event study uses the draws of
* effect_data.py instead of set seed 10.
clear all
do effect_setup.do
parity_open ch17

use "$fx/google_stock.dta", clear
summarize google_return if date <= date("2015-07-31", "YMD")
generate AR_mean = google_return - r(mean)
generate AR_market = google_return - sp500_return
regress google_return sp500_return if date <= date("2015-07-31", "YMD")
pex ex17_1_market
predict risk_predict
generate AR_risk = google_return - risk_predict
generate obs = date >= date("2015-08-06", "YMD") & date <= date("2015-08-24", "YMD")
psum ex17_2_AR AR_mean AR_market AR_risk
preserve
keep if obs
psum ex17_3_AR_window AR_mean AR_market AR_risk
restore
summarize AR_risk if date == date("2015-08-11", "YMD")
psc ex17_4_AR_aug11 r(mean)

* 17.3  Event studies with several affected groups
import delimited using "$fx/sim_ch17_group.csv", clear asdouble
generate group = floor((i - 1)/10)
generate t = mod((i - 1), 10) + 1
generate double Y = e + 1*(t == 6)
regress Y ib5.t, vce(cluster group) nocons
pex ex17_5_group
parity_close
