* Cameron, Analysis of Economics Data (2022)
* Chapter 4 -- statistical inference for the mean (aed_ch04.do).
clear all
do aed_setup.do
parity_open ch04

* --- 4.1-4.3 mean earnings and confidence intervals
use "$dd/AED_EARNINGS.DTA", clear
psumm sec4_1_summ earnings education age gender
mean earnings
pmean sec4_3_mean95
mean earnings, level(90)
pmean sec4_3_mean90
mean earnings, level(99)
pmean sec4_3_mean99

* --- 4.4-4.5 ttest earnings = 40000 (4.7: r(p_u) is the one-sided p)
ttest earnings = 40000
ptt sec4_5_earnings

* --- 4.6 examples
use "$dd/AED_GASPRICE.DTA", clear
psumm sec4_6_gas_summ price
ttest price = 3.81
ptt sec4_6_gas

use "$dd/AED_EARNINGSMALE.DTA", clear
psumm sec4_6_male_summ earnings education age gender
summarize earnings, detail
pnum sec4_6_male_detail N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
pnum sec4_6_male_detail p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90)
pnum sec4_6_male_detail p95 r(p95) p99 r(p99) sum r(sum) min r(min) max r(max)
ttest earnings = 50000
ptt sec4_6_male

use "$dd/AED_REALGDPPC.DTA", clear
ttest growth = 2.0
ptt sec4_6_growth

* --- 4.8 proportion: 480 of 921, H0: p = 0.5
prtesti 921 `=480/921' 0.5
pnum sec4_8_prop z r(z) p r(p) est r(P_1) se sqrt(r(P_1)*(1-r(P_1))/921)

parity_close
