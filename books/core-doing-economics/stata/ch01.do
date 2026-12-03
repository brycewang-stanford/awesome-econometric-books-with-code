* CORE Doing Economics, Project 1 -- measuring climate change (ch01.do).
clear all
do ce_setup.do
parity_open ch01

import delimited using "$ce/NH.Ts+dSST.csv", varnames(2) case(preserve) asdouble clear
destring _all, replace force
tempfile temps
save `temps'

* 1.2 quantiles of 1951-1980 monthly anomalies, shares in 1981-2010
keep Year Jan-Dec
rename (Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec) (m#), addnumber
reshape long m, i(Year) j(month)
pq7 m 0.3 if inrange(Year, 1951, 1980)
scalar q30 = r(q)
pq7 m 0.7 if inrange(Year, 1951, 1980)
scalar q70 = r(q)
pnum sec1_2_quantiles q30 q30 q70 q70
count if inrange(Year, 1981, 2010) & !missing(m)
scalar n = r(N)
count if inrange(Year, 1981, 2010) & m < q30
scalar below = r(N)/n
count if inrange(Year, 1981, 2010) & m > q70 & !missing(m)
pnum sec1_2_shares below below above r(N)/n

* seasonal means and variances by period (1922-1950, 1951-1980, 1981-2010)
use `temps', clear
keep Year DJF MAM JJA SON
rename (DJF MAM JJA SON) (v=)
reshape long v, i(Year) j(season) string
gen period = cond(inrange(Year, 1922, 1950), 1, cond(inrange(Year, 1951, 1980), 2, ///
    cond(inrange(Year, 1981, 2010), 3, .)))
pcol sec1_2_season_mean mean v, by(season period)
pcol sec1_2_season_var var v, by(season period)

* 1.3 June CO2 (trend) and June anomaly
import delimited using "$ce/1_CO2-data.csv", varnames(1) case(preserve) asdouble clear
keep if Month == 6
merge 1:1 Year using `temps', keep(match) nogenerate
correlate Jun Trend
pnum sec1_3_corr r r(rho) N r(N)

parity_close
