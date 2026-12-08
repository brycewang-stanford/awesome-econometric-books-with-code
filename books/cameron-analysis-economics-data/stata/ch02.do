* Cameron, Analysis of Economics Data (2022)
* Chapters 1-2 -- univariate data summary (aed_ch01.do, aed_ch02.do).
clear all
do aed_setup.do
parity_open ch02

* --- Chapter 1: summarize of the house data
use "$dd/AED_HOUSE.DTA", clear
psumm sec1_1_house price size bedrooms bathrooms lotsize age monthsold list

* --- 2.1 Table 2.1
use "$dd/AED_EARNINGS.DTA", clear
psumm sec2_1_summ earnings education age gender
summarize earnings, detail
pnum sec2_1_detail N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
pnum sec2_1_detail p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90)
pnum sec2_1_detail p95 r(p95) p99 r(p99) sum r(sum) min r(min) max r(max)

* --- 2.2 Table 2.2: tabulate earningsrange
generate earningsrange = int(earnings/15000)
tabulate earningsrange, matcell(F)
pmat sec2_2_tab F

* Figure 2.5: kdensity at a grid of 50 points, default and bwidth(5000)
quietly summarize earnings
generate double grid = r(min) + (_n - 1)*(r(max) - r(min))/49 in 1/50
kdensity earnings, generate(fdef) at(grid) nograph
pnum sec2_2_bw bw r(bwidth)
kdensity earnings, bwidth(5000) generate(f5000) at(grid) nograph
forvalues j = 1/50 {
    pnum sec2_2_kdens d`j' fdef[`j']
    pnum sec2_2_kdens5000 d`j' f5000[`j']
}

* --- real GDP per capita
use "$dd/AED_REALGDPPC.DTA", clear
psumm sec2_2_gdp gdpc1 gdp gdpdef quarter popthm year realgdp gdppc realgdppc growth

* --- 2.3 health expenditure categories
use "$dd/AED_HEALTHCATEGORIES.DTA", clear
psumm sec2_3_health expenditures exp_short

* --- 2.4 fishing mode
use "$dd/AED_FISHING.DTA", clear
psumm sec2_4_fishing mode price crate dbeach dpier dprivate dcharter pbeach ppier pprivate pcharter qbeach qpier qprivate qcharter income one
tabulate mode, matcell(F)
pmat sec2_4_mode F

* --- 2.5 log earnings
use "$dd/AED_EARNINGS.DTA", clear
generate double lnearns = ln(earnings)
psumm sec2_5_lnearns lnearns

* --- 2.6 monthly home sales
use "$dd/AED_MONTHLYHOMESALES.DTA", clear
psumm sec2_6_sales year exsales exsales_sa exsales_ma11 construct construct_sa
keep if year >= 2005
psumm sec2_6_sales05 year exsales exsales_sa exsales_ma11 construct construct_sa

parity_close
