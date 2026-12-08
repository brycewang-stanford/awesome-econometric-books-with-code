* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 1 -- The first time (the authors' an1cmdkkh.do).
* describe, list, dir, search, help and the box plot are left out.
clear all
do kk_setup.do
parity_open ch01

use "$dd/data1", clear
drop ymove - xweights

* summarize income (zero incomes still in)
psumm sec1_1_summ income
psumm sec1_1_summ_all ybirth sex mar edu yedu voc emp egp income hhinc hhsize
psumm sec1_1_men income if sex == 1
psumm sec1_1_women income if sex == 2

* mvdecode income, mv(0=.c)
mvdecode income, mv(0=.c)
forvalues s = 1/2 {
    quietly summarize income if sex == `s'
    pnum sec1_2_bysex N`s' r(N) mean`s' r(mean) sd`s' r(sd) min`s' r(min) max`s' r(max)
}

* summarize income, detail
quietly summarize income, detail
pnum sec1_2_detail N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis) p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90) p95 r(p95) p99 r(p99) sum r(sum)

* by sex: summarize income if edu == 4, detail
forvalues s = 1/2 {
    quietly summarize income if sex == `s' & edu == 4, detail
    pnum sec1_2_detail_edu4 N`s' r(N) mean`s' r(mean) sd`s' r(sd) p25_`s' r(p25) p50_`s' r(p50) p75_`s' r(p75) skew`s' r(skewness) kurt`s' r(kurtosis)
}

* tabulate sex
quietly count if sex == 1
local m = r(N)
quietly count if sex == 2
pnum sec1_3_tab_sex male `m' female r(N)

* tabulate emp sex: cell counts, Pearson chi2 (tabulate, chi2)
foreach e in 1 2 4 5 {
    forvalues s = 1/2 {
        quietly count if emp == `e' & sex == `s'
        pnum sec1_3_tab_emp_sex n`e'_`s' r(N)
    }
}
quietly tabulate emp sex, chi2
pnum sec1_3_tab_emp_sex_chi2 chi2 r(chi2) p r(p) N r(N)

* the first regression
generate men = 1 if sex == 1
replace men = 0 if sex == 2
generate emp3 = emp if emp <= 2
replace emp3 = 3 if emp == 4
regress income men i.emp3
pex sec1_4_reg

parity_close
