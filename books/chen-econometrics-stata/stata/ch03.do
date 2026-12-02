* 陈强《计量经济学及Stata应用》2e, Chapter 3 -- Probability and statistics review
* (Chapter_03.do): summary statistics of grilic.dta (3.5), conditional means
* (3.6) and the normal distribution (3.8). Dropped: the graphs (twoway function,
* hist, kdensity) and describe.
clear all
do cq_setup.do
parity_open ch03

* 3.5
use "$cq/grilic.dta", clear
sum
foreach v of varlist _all {
    quietly summarize `v'
    pnum sec3_5_sum N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
sum lnw,detail
pnum sec3_5_detail N r(N) mean r(mean) sd r(sd) Var r(Var) skewness r(skewness) kurtosis r(kurtosis) ///
    min r(min) p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90) p95 r(p95) ///
    p99 r(p99) max r(max)
gen wage=exp(lnw)

* 3.6
sum lnw
pnum sec3_6_all N r(N) mean r(mean) sd r(sd)
sum lnw if s==16
pnum sec3_6_s16 N r(N) mean r(mean) sd r(sd)
sum lnw if rns==0
pnum sec3_6_rns0 N r(N) mean r(mean) sd r(sd)
local m0 = r(mean)
local n0 = r(N)
sum lnw if rns==1
pnum sec3_6_rns1 N r(N) mean r(mean) sd r(sd)
local m1 = r(mean)
local n1 = r(N)
dis 5.725644*(554/(554+204))+5.581083*(204/(554+204))
* the same with the unrounded means: the law of iterated expectations
psc sec3_6_lie `m0'*(`n0'/(`n0'+`n1'))+`m1'*(`n1'/(`n0'+`n1'))
sum lnw

* 3.8
dis normal(1.96)
psc sec3_8_normal normal(1.96)

parity_close
