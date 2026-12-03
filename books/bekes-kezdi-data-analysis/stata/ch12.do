* Békés and Kézdi, Chapter 12 -- regression with time series data (ch12.do).
* After the authors' ch12-stock-returns-risk.do, ch12-arizona-electricity.do,
* ch12-randomwalk-simul.do and ch12-serialcorr-simul.do.
clear all
do bk_setup.do
parity_open ch12

* ---- 12.1 stock returns, monthly
use "$bk/stock-prices-daily.dta", clear
sort date
keep if month!=month[_n+1]
ptab ex12_1_years year
tsset ym
generate r_MSFT = 100 * (p_MSFT - p_MSFT[_n-1]) / p_MSFT[_n-1]
generate r_SP500 = 100 * (p_SP500 - p_SP500[_n-1]) / p_SP500[_n-1]
foreach v in p_MSFT p_SP500 r_MSFT r_SP500 {
    pperron `v'
    pnum ex12_1_pperron Zt_`v' r(Zt) Zrho_`v' r(Zrho) p_`v' r(pval)
}
foreach v in r_MSFT r_SP500 {
    quietly summarize `v'
    pnum ex12_1_summ min_`v' r(min) max_`v' r(max) mean_`v' r(mean) sd_`v' r(sd) N_`v' r(N)
}
regress r_MSFT r_SP500, robust
pex ex12_1_monthly_pct
generate dlnp_MSFT = ln(p_MSFT) - ln(p_MSFT[_n-1])
generate dlnp_SP500 = ln(p_SP500) - ln(p_SP500[_n-1])
regress dlnp_MSFT dlnp_SP500, robust
pex ex12_1_monthly_log

* daily
use "$bk/stock-prices-daily.dta", clear
tsset date
generate r_MSFT = 100 * (p_MSFT - p_MSFT[_n-1]) / p_MSFT[_n-1]
generate r_SP500 = 100 * (p_SP500 - p_SP500[_n-1]) / p_SP500[_n-1]
generate dlnp_MSFT = ln(p_MSFT) - ln(p_MSFT[_n-1])
generate dlnp_SP500 = ln(p_SP500) - ln(p_SP500[_n-1])
regress r_MSFT r_SP500, robust
pex ex12_1_daily_pct
regress dlnp_MSFT dlnp_SP500, robust
pex ex12_1_daily_log

* ---- 12.2 electricity and temperature
import delimited using "$bk/electricity_resid_AZ.csv", clear asdouble
rename my mystring
generate date = date(mystring, "MY", 2020)
generate month = month(date)
generate year = year(date)
generate ym = ym(year, month)
drop mystring date
rename q Q
generate lnQ = ln(Q)
tempfile elec
save `elec'

import delimited using "$bk/climate_Phoenix_AZ.csv", clear asdouble
generate tempdate = date(date, "YM")
generate year = year(tempdate)
generate month = month(tempdate)
generate ym = ym(year, month)
rename cldd cd
rename htdd hd
drop date tempdate station name
foreach x in cd hd dx70 dx90 {
    generate `x'avg = `x' / 30
    replace `x'avg = `x' / 31 if inlist(month, 1, 3, 5, 7, 8, 10, 12)
    replace `x'avg = `x' / 28 if month==2
}
foreach v in cdavg hdavg dx70avg dx90avg {
    quietly summarize `v'
    pnum ex12_2_climate N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
merge 1:1 ym using `elec', nogen
keep if year>=2001
keep if year<=2017
tsset ym
foreach v in Q lnQ cdavg hdavg {
    quietly summarize `v', detail
    pnum ex12_2_summ N_`v' r(N) min_`v' r(min) max_`v' r(max) mean_`v' r(mean) p50_`v' r(p50) sd_`v' r(sd)
}
generate dlnQ = d.lnQ
generate dcd = d.cdavg
generate dhd = d.hdavg
newey dlnQ dcd dhd, lag(12)
pex ex12_2_newey
newey dlnQ dcd dhd i.month, lag(12)
pex ex12_2_newey_month
regress dlnQ dcd dhd i.month
pex ex12_2_ols_month
generate dlnQlag = L.dlnQ
regress dlnQ dcd dhd dlnQlag i.month
pex ex12_2_lagdep
correlate dlnQ L.dlnQ
pnum ex12_2_autocorr r r(rho) N r(N)
generate ldcd = L.dcd
generate l2dcd = L2.dcd
generate ldhd = L.dhd
generate l2dhd = L2.dhd
regress dlnQ dcd ldcd l2dcd dhd ldhd l2dhd i.month
pex ex12_2_dlag
generate dcd_cumul = L2.dcd
generate dhd_cumul = L2.dhd
generate ddcd = D.dcd
generate ddhd = D.dhd
regress dlnQ dcd_cumul dhd_cumul L(0/1).ddcd L(0/1).ddhd i.month
pex ex12_2_cumul

* ---- 12.3 simulated series (draws from bk_sim.py)
import delimited using "$bk/sim/ch12_series.csv", clear asdouble
generate t = _n
tsset t
forvalues i = 1/5 {
    generate y`i' = 0 if t==1
    replace y`i' = y`i'[_n-1] + e`i' if t>1
}
forvalues i = 1/5 {
    quietly summarize y`i'
    pnum ex12_3_rw mean_y`i' r(mean) sd_y`i' r(sd) min_y`i' r(min) max_y`i' r(max)
}
drop y1-y5
generate y1 = u1
generate y2 = 0 if t==1
replace y2 = 0.8*y2[_n-1] + u2 if t>1
foreach v in y1 y2 {
    quietly summarize `v'
    pnum ex12_3_serial mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
regress y2 L.y2
pex ex12_3_ar1

parity_close
