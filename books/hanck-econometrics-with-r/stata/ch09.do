* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 9 -- assessing studies based on multiple regression (ch09.do). The
* simulated data are the ones ch09_assessing_studies.py writes to $hk/sim
* (run it first).
clear all
do hk_setup.do
parity_open ch09

* 9.2 threats to internal validity
import delimited "$hk/sim/ch09_misspec.csv", asdouble case(preserve) clear
regress Y X
pex sec9_2_misspec
import delimited "$hk/sim/ch09_measerr.csv", asdouble case(preserve) clear
regress Y X
pex sec9_2_noerror
regress Y Xerr
pex sec9_2_error
import delimited "$hk/sim/ch09_selection.csv", asdouble case(preserve) clear
regress Y X if random == 0
pex sec9_2_c1
regress Y X if X < 45
pex sec9_2_c2
regress Y X if X <= 55 & Y >= 100
pex sec9_2_c3
import delimited "$hk/CigarettesSW.csv", asdouble clear
keep if year == 1995
gen double lpacks = ln(packs)
gen double lprice = ln(price)
regress lpacks lprice
pex sec9_2_cigcon

* 9.4 California and Massachusetts
import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2
gen double lninc = ln(income)
regress score STR english lunch lninc
scalar bCA = _b[STR]
foreach v in score STR english lunch income {
    quietly summarize `v'
    scalar CAm_`v' = r(mean)
    scalar CAs_`v' = r(sd)
}
quietly summarize score
scalar sdCA = r(sd)

import delimited "$hk/MASchools.csv", asdouble clear
gen double score = score4
gen double STR = stratio
foreach v in score STR english lunch income {
    quietly summarize `v'
    scalar MAm_`v' = r(mean)
    scalar MAs_`v' = r(sd)
}
local args
foreach s in CAm CAs MAm MAs {
    foreach v in score STR english lunch income {
        local args `args' `s'_`v' `s'_`v'
    }
}
pnum sec9_4_table `args'

gen double inc2 = income^2
gen double inc3 = income^3
gen double lninc = ln(income)
regress score income
pex sec9_4_MA_linear
regress score lninc
pex sec9_4_MA_linlog
regress score income inc2 inc3
pex sec9_4_MA_cubic

quietly summarize english, detail
gen double HiEL = english > r(p50)
gen double STR2 = STR^2
gen double STR3 = STR^3
gen double HiEL_STR = HiEL*STR
regress score STR, vce(robust)
pex sec9_4_TSMA1
regress score STR english lunch lninc, vce(robust)
pex sec9_4_TSMA2
regress score STR english lunch income inc2 inc3, vce(robust)
pex sec9_4_TSMA3
scalar bMA = _b[STR]
test inc2 inc3
psc sec9_4_F3_inc r(F)
regress score STR STR2 STR3 english lunch income inc2 inc3, vce(robust)
pex sec9_4_TSMA4
test STR STR2 STR3
psc sec9_4_F4_str r(F)
test STR2 STR3
psc sec9_4_F4_str23 r(F)
test inc2 inc3
psc sec9_4_F4_inc r(F)
regress score STR HiEL inc2 inc3 HiEL_STR lunch income, vce(robust)
pex sec9_4_TSMA5
test STR HiEL_STR
psc sec9_4_F5_str r(F)
test inc2 inc3
psc sec9_4_F5_inc r(F)
test HiEL HiEL_STR
psc sec9_4_F5_hiel r(F)
regress score STR inc2 inc3 lunch income, vce(robust)
pex sec9_4_TSMA6
test inc2 inc3
psc sec9_4_F6_inc r(F)
quietly summarize score
pnum sec9_4_effect MA bMA/r(sd)*(-2) CA bCA/sdCA*(-2)

parity_close
