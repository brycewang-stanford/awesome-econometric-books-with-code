* ISLP, lab of Chapter 11 (survival analysis) -- Stata reference run (ch11.do).
clear all
do isl_setup.do
parity_open ch11

use "$isl/BrainCancer.dta", clear
stset time, failure(status)
sts generate S = s
sts generate seS = se(s)
local args
foreach t in 10 20 40 60 {
    * the estimate just after t: the smallest S among records with time <= t
    quietly summarize S if _t <= `t'
    local s = r(min)
    quietly summarize seS if _t <= `t' & S == `s'
    local args `args' S_`t' `s' se_`t' `r(max)'
}
pnum sec11_8_1_km `args'
sts test sex
psc sec11_8_1_logrank r(chi2)
stcox i.sex, efron nohr
pex sec11_8_1_cox_sex
psc sec11_8_1_cox_sex_lr e(chi2)
stcox i.sex i.diagnosis i.loc ki gtv i.stereo if !missing(diagnosis), efron nohr
pex sec11_8_1_cox_all

use "$isl/Publication.dta", clear
stset time, failure(status)
sts test posres
psc sec11_8_2_logrank r(chi2)
stcox posres, efron nohr
pex sec11_8_2_cox_posres
stcox posres multi clinend sampsize budget impact, efron nohr
pex sec11_8_2_cox_all

import delimited using "$isl/draws/callcenter.csv", clear
stset wait, failure(failed)
sts test center
psc sec11_8_3_logrank_center r(chi2)
sts test time_of_day
psc sec11_8_3_logrank_time r(chi2)
stcox i.center, efron nohr
psc sec11_8_3_cox_center_lr e(chi2)
stcox i.time_of_day, efron nohr
psc sec11_8_3_cox_time_lr e(chi2)
stcox operators i.center i.time_of_day, efron nohr
pex sec11_8_3_cox_all

parity_close
