* Hansen, Econometrics, Chapter 18: difference in differences -- Stata
* reference run of chapter18.do. Month and year dummies are not compared.
clear all
do hansen_setup.do
parity_open ch18

use "$h/CK1994", clear
gen fte = empft + emppt/2 + nmgrs
drop if fte == .
bys store: gen nperiods = [_N]
keep if nperiods == 2
foreach s in 1 0 {
    foreach t in 0 1 {
        summarize fte if state == `s' & time == `t'
        psc sec18_2_mean_s`s't`t' r(mean)
    }
}
gen treatment = time*state
reg fte state time treatment, cluster(store)
pex sec18_3_did
xtset state
xtreg fte treatment time, fe
pkeep sec18_4_fe_state treatment time
xtset store
xtreg fte treatment time, fe vce(robust)
pkeep sec18_4_fe_store treatment time
xtreg fte treatment time hoursopen, fe vce(robust)
pkeep sec18_6_hours treatment time hoursopen
foreach r in southj centralj northj pa1 pa2 {
    foreach t in 0 1 {
        summarize fte if `r' == 1 & time == `t'
        psc sec18_7_mean_`r'_t`t' r(mean)
    }
}
gen treat_southj = time*southj
gen treat_northj = time*northj
gen treat_pa1 = time*pa1
xtreg fte treatment time treat_southj treat_northj, fe vce(robust)
pkeep sec18_7_regions treatment time treat_southj treat_northj
testparm treat_southj treat_northj
psc sec18_7_regions_F r(F)
xtreg fte treatment time treat_pa1, fe vce(robust)
pkeep sec18_7_pa treatment time treat_pa1
testparm treat_pa1
psc sec18_7_pa_F r(F)

use "$h/DS2004", clear
drop if month == 7
gen after = (month > 7)
gen treatment = sameblock*after
foreach a in 0 1 {
    foreach b in 1 0 {
        summarize thefts if after == `a' & sameblock == `b'
        psc sec18_8_mean_a`a'b`b' r(mean)
    }
}
xtset block
xtreg thefts treatment i.month, fe vce(robust)
pkeep sec18_8_fe treatment
foreach m in 4 5 6 8 9 10 11 12 {
    foreach b in 1 0 {
        summarize thefts if month == `m' & sameblock == `b'
        psc sec18_8_month`m'_b`b' r(mean)
    }
}
gen treatment4 = sameblock*(month == 4)
gen treatment8 = sameblock*(month == 8)
gen treatment9 = sameblock*(month == 9)
gen treatment10 = sameblock*(month == 10)
gen treatment11 = sameblock*(month == 11)
xtreg thefts treatment treatment8 treatment9 treatment10 treatment11 i.month, fe vce(robust)
pkeep sec18_9_dynamic treatment treatment8 treatment9 treatment10 treatment11
testparm treatment8 treatment9 treatment10 treatment11
psc sec18_9_dynamic_F r(F)
xtreg thefts treatment treatment4 i.month, fe vce(robust)
pkeep sec18_10_pretrend treatment treatment4
testparm treatment4
psc sec18_10_pretrend_F r(F)

use "$h/BMN2016", clear
xtset id year
xtreg logliq i.year liqonsun liqoffsun unempw liqOnOutflows liqOffOutflows, r fe
pkeep sec18_12_bmn liqonsun liqoffsun unempw liqOnOutflows liqOffOutflows
testparm i.year
psc sec18_12_bmn_F r(F)
xtreg logliq i.year id#c.year liqonsun liqoffsun unempw liqOnOutflows liqOffOutflows, r fe
pkeep sec18_13_trends liqonsun liqoffsun unempw liqOnOutflows liqOffOutflows

parity_close
