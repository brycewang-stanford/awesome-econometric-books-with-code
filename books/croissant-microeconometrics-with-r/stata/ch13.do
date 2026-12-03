* Croissant, Microeconometrics with R, Chapter 13 (ch13.do).
clear all
do mx_setup.do
parity_open ch13

* Kaplan-Meier survival and its standard error at given durations (after stset)
capture program drop pkm
program define pkm
    gettoken id 0 : 0
    tempvar s se
    sts generate `s' = s `se' = se(s)
    foreach t of local 0 {
        quietly summarize _t if _t <= `t' & _st
        if r(N) == 0 {
            * before the first duration: S = 1
            file write pfile "`id',S`t',1,0" _n
            continue
        }
        scalar km_m = r(max)
        quietly summarize `s' if _t == scalar(km_m) & _st
        local sv = r(min)
        quietly summarize `se' if _t == scalar(km_m) & _st
        * Greenwood's standard error is missing (zero) while S = 1
        file write pfile "`id',S`t'," %21.0g (`sv') "," %21.0g (cond(missing(r(min)), 0, r(min))) _n
    }
end

use "$mx/oil.dta", clear
gen ev = 1
stset dur, failure(ev)
pkm sec13_2_km_oil 10 30 60 100
stci
scalar med_oil = r(p50)
streg p98 varp98, dist(exponential) time
pex sec13_3_oil_exp
gen ldur = log(dur)
regress ldur p98 varp98
pex sec13_3_oil_lm

use "$mx/retirement.dta", clear
keep id durf censf
duplicates drop
gen ev = censf != 1
stset durf, failure(ev)
pkm sec13_2_km_ret 6 10 15 20
stci
pnum sec13_2_medians oil med_oil ret r(p50)

use "$mx/unemp_teachers.dta", clear
keep if training == 0
replace time = time/365.25
gen male = gender == 2
gen lwage = log(wage)
stset time, failure(spell)
sts test male
pnum sec13_2_logrank chi2 r(chi2)
preserve
keep if male == 0
pkm sec13_2_km_female 0.25 0.5 1
restore
preserve
keep if male == 1
pkm sec13_2_km_male 0.25 0.5 1
restore

streg age male lwage, dist(exponential) time
pex sec13_3_un_exp
streg age male lwage, dist(weibull) time
pex sec13_3_un_wei
file write pfile "sec13_3_un_wei,log(sigma)," %21.0g (-_b[/ln_p]) "," %21.0g (_se[/ln_p]) _n
scalar l_wei = exp(-(_b[_cons] + 35*_b[age] + _b[male] + log(10)*_b[lwage]))
scalar s_wei = exp(_b[/ln_p])
streg age male lwage, dist(lognormal) time
pex sec13_3_un_lnorm
file write pfile "sec13_3_un_lnorm,log(sigma)," %21.0g (_b[/lnsigma]) "," %21.0g (_se[/lnsigma]) _n
scalar l_lnorm = exp(-(_b[_cons] + 35*_b[age] + _b[male] + log(10)*_b[lwage]))
scalar s_lnorm = exp(_b[/lnsigma])
streg age male lwage, dist(loglogistic) time
pex sec13_3_un_llog
file write pfile "sec13_3_un_llog,log(sigma)," %21.0g (_b[/lngamma]) "," %21.0g (_se[/lngamma]) _n
scalar l_llog = exp(-(_b[_cons] + 35*_b[age] + _b[male] + log(10)*_b[lwage]))
scalar s_llog = exp(-_b[/lngamma])
pnum sec13_3_hazard_par l_llog l_llog l_wei l_wei l_lnorm l_lnorm s_llog s_llog s_lnorm s_lnorm s_wei s_wei
streg age male lwage, dist(weibull)
pnum sec13_3_weib_ph _cons _b[_cons] age _b[age] male _b[male] lwage _b[lwage] shape exp(_b[/ln_p])
stcox age male lwage, efron nohr
pex sec13_3_cox
streg age male lwage, dist(weibull) frailty(gamma) time
pex sec13_4_gamma_weibull
file write pfile "sec13_4_gamma_weibull,log(sigma)," %21.0g (-_b[/ln_p]) "," %21.0g (_se[/ln_p]) _n
file write pfile "sec13_4_gamma_weibull,log(theta)," %21.0g (_b[/lntheta]) "," %21.0g (_se[/lntheta]) _n

* kakadu (envcon, major: 1 no 2 yes)
use "$mx/kakadu.dta", clear
gen llo = log(cond(lower == 0, ., lower))
gen lhi = log(cond(upper == 999, ., upper))
intreg llo lhi jobs lowrisk aboriginal finben mineparks moreparks i.envcon age income i.major
pex sec13_6_kak_ln

parity_close
