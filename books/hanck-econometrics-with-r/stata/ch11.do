* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 11 -- regression with a binary dependent variable (ch11.do).
clear all
do hk_setup.do
parity_open ch11

import delimited "$hk/HMDA.csv", asdouble clear
foreach v in deny phist insurance selfemp single hschool condomin {
    gen double `v'_ = `v' == "yes"
    drop `v'
    rename `v'_ `v'
}
gen double black = afam == "yes"

* 11.1 linear probability model
regress deny pirat, vce(robust)
pex sec11_1_lpm1
regress deny pirat black, vce(hc3)
pex sec11_1_lpm2

* 11.2 probit and logit
probit deny pirat, vce(robust)
pex sec11_2_probit
pnum sec11_2_probit_change p03 normal(_b[_cons]+_b[pirat]*0.3) p04 normal(_b[_cons]+_b[pirat]*0.4) diff normal(_b[_cons]+_b[pirat]*0.4)-normal(_b[_cons]+_b[pirat]*0.3)
probit deny pirat black, vce(robust)
pex sec11_2_probit2
pnum sec11_2_probit2_diff white normal(_b[_cons]+_b[pirat]*0.3) black normal(_b[_cons]+_b[pirat]*0.3+_b[black]) diff normal(_b[_cons]+_b[pirat]*0.3+_b[black])-normal(_b[_cons]+_b[pirat]*0.3)
* 11.3 pseudo R2
pnum sec11_3_pseudoR2 pseudoR2 e(r2_p) by_hand 1-e(ll)/e(ll_0)
logit deny pirat, vce(robust)
pex sec11_2_logit
logit deny pirat black, vce(robust)
pex sec11_2_logit2
pnum sec11_2_logit2_diff white invlogit(_b[_cons]+_b[pirat]*0.3) black invlogit(_b[_cons]+_b[pirat]*0.3+_b[black]) diff invlogit(_b[_cons]+_b[pirat]*0.3+_b[black])-invlogit(_b[_cons]+_b[pirat]*0.3)

* 11.4 the HMDA application
local args
foreach v in pirat hirat lvrat chist mhist phist insurance selfemp single hschool unemp condomin black deny {
    quietly summarize `v'
    local args `args' `v' `=r(mean)'
}
pnum sec11_4_means `args'

gen double lvrat_medium = lvrat >= 0.8 & lvrat <= 0.95
gen double lvrat_high = lvrat > 0.95
gen double mhist3 = mhist == 3
gen double mhist4 = mhist == 4
forvalues k = 3/6 {
    gen double chist`k' = chist == `k'
}
gen double black_pirat = black*pirat
gen double black_hirat = black*hirat
local base black pirat hirat lvrat_medium lvrat_high chist mhist phist insurance selfemp
local extra single hschool unemp

* the "average" applicant, black and white
foreach v in pirat hirat chist mhist unemp {
    quietly summarize `v'
    scalar m_`v' = r(mean)
}
regress deny `base', vce(robust)
pex sec11_4_lpm
estimates store m1
logit deny `base', vce(robust)
pex sec11_4_logit
estimates store m2
probit deny `base', vce(robust)
pex sec11_4_probit1
estimates store m3
probit deny `base' `extra', vce(robust)
pex sec11_4_probit2
estimates store m4
probit deny `base' `extra' condomin mhist3 mhist4 chist3 chist4 chist5 chist6, vce(robust)
pex sec11_4_probit3
estimates store m5
probit deny `base' `extra' black_pirat black_hirat, vce(robust)
pex sec11_4_probit4
estimates store m6
test black_pirat black_hirat
psc sec11_4_F_inter r(chi2)/r(df)
test black black_pirat black_hirat
psc sec11_4_F_race r(chi2)/r(df)

clear
set obs 2
gen double black = _n - 1
foreach v in pirat hirat chist mhist unemp {
    gen double `v' = m_`v'
}
foreach v in lvrat_medium lvrat_high phist insurance selfemp single condomin mhist3 mhist4 chist3 chist4 chist5 chist6 {
    gen double `v' = 0
}
gen double hschool = 1
gen double black_pirat = black*pirat
gen double black_hirat = black*hirat
local args
forvalues j = 1/6 {
    estimates restore m`j'
    if `j' == 1 predict double p`j', xb
    else predict double p`j', pr
    local args `args' m`j' p`j'[2]-p`j'[1]
}
pnum sec11_4_black_diff `args'

parity_close
