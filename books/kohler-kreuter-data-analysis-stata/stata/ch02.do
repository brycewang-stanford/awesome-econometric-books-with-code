* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 2 -- Working with do-files (the authors' an2kkh.do).
clear all
do kk_setup.do
parity_open ch02

use "$dd/data1", clear
drop ymove - xweights
quietly summarize income
pnum sec2_1_summ N r(N) mean r(mean) sd r(sd)
mvdecode income, mv(0=.c)
quietly summarize income, detail
pnum sec2_1_detail N r(N) mean r(mean) sd r(sd) p50 r(p50) skewness r(skewness)

* tabulate emp sex, column nofreq: column percentages
quietly count if !missing(emp, sex)
foreach e in 1 2 4 5 {
    forvalues s = 1/2 {
        quietly count if emp == `e' & sex == `s'
        local n = r(N)
        quietly count if sex == `s' & !missing(emp)
        pnum sec2_2_colpct pct`e'_`s' 100*`n'/r(N)
    }
}

generate men = sex == 1
generate emp3 = emp if emp != 5
regress income men i.emp3
pex sec2_3_reg1

generate age = 2020 - ybirth
* center age if !mi(income,emp)   (ssc center: c_age = age - mean in that sample)
quietly summarize age if !mi(income, emp)
generate c_age = age - r(mean) if !mi(income, emp)
psc sec2_4_meanage r(mean)
regress income i.emp c.men##c.c_age
pex sec2_4_reg2

parity_close
