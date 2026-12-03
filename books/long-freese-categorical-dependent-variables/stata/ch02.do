* Long and Freese (2014), Chapter 2 -- introduction to Stata (rm3ch2-stata.do)
* and the chapter's tutorial (tutorial.do). Results are named sec2_<step>_<what>,
* the steps numbered in the order of the do-file (1 tables and summaries,
* 2 new variables, 3 recode, 4 chi-squared test, 5 the tutorial).
clear all
do lf_setup.do
parity_open ch02

* tables and summaries
use "$lf/binlfp4", clear
tabulate hc wc, matcell(C)
pmx sec2_1_tab_hc_wc C
tabulate hc wc if age>40, matcell(C)
pmx sec2_1_tab_hc_wc_age40 C
foreach v in inc k5 wc {
    quietly summarize `v'
    pnum sec2_1_sum_`v' mean r(mean) sd r(sd) min r(min) max r(max) N r(N)
}
quietly summarize inc if age>=25 & age<=65
pnum sec2_1_sum_inc_age mean r(mean) N r(N)
summarize inc, detail
pnum sec2_1_inc_detail p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) ///
    p90 r(p90) p95 r(p95) p99 r(p99) var r(Var) skew r(skewness) kurt r(kurtosis)
* creating variables
gen agesq = age^2
gen lnage = ln(age)
gen age4 = age
replace age4 = 40 if age<40
foreach v in agesq lnage age4 {
    quietly summarize `v'
    pnum sec2_2_gen_`v' mean r(mean) sd r(sd)
}
* recode
use "$lf/recodedata4", clear
recode origvar (1=2) (3=4), generate(myvar1)
recode origvar (2=1) (*=0), generate(myvar2)
recode origvar (2=1) (nonmissing=0), generate(myvar3)
recode origvar (1/4=2), generate(myvar4)
recode origvar (1 3 4 5=7), generate(myvar5)
recode origvar (min/5=min), generate(myvar6)
recode origvar (missing=9), generate(myvar7)
forvalues j = 1/7 {
    quietly summarize myvar`j'
    pnum sec2_3_recode`j' mean r(mean) N r(N)
}
* a chi-squared test
use "$lf/binlfp4", clear
tabulate lfp wc, cell miss nolabel chi2 nokey
pnum sec2_4_chi2_lfp_wc chi2 r(chi2) p r(p)

* tutorial: science4
use "$lf/science4", clear
quietly summarize work
pnum sec2_5_tut_work mean r(mean) N r(N)
generate isfac = (work==1) if work<.
quietly summarize isfac
pnum sec2_5_tut_isfac mean r(mean) N r(N)
generate jobprst = job
recode jobprst .=. 1/1.99=1 2/2.99=2 3/3.99=3 4/5=4
tabulate jobprst, missing matcell(C)
pmx sec2_5_tut_jobprst C
generate pubsum = pub3 + pub6 + pub9
foreach v in pub3 pub6 pub9 pubsum {
    quietly summarize `v'
    pnum sec2_5_tut_`v' mean r(mean) sd r(sd) N r(N)
}

parity_close
