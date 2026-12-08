* Verbeek, A Guide to Modern Econometrics, Chapter 2 (ch02.do).
clear all
do vb_setup.do
parity_open ch02

use "$dta/wages1.dta", clear
regress wage male
pex ex2_1
regress wage male school exper
pex ex2_2
test school exper
psc ex2_2_f r(F)

use "$dta/capm2.dta", clear
foreach v in food dur con {
    regress r`v' rmrf, noconstant
    pex ex2_3_`v'
}
foreach v in food dur con {
    regress r`v' rmrf
    pex ex2_4_`v'
}
foreach v in food dur con {
    regress r`v' rmrf jandum
    pex ex2_5_`v'
}

use "$dta/wages1.dta", clear
generate byte female = 1 - male
regress wage male
pex ex2_7_male
regress wage female
pex ex2_7_female
regress wage male female, noconstant
pex ex2_7_both

parity_close
