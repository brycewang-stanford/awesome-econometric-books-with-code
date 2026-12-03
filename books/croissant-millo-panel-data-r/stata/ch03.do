* Croissant and Millo, Panel Data Econometrics with R, Chapter 3 (ch03.do).
clear all
do cm_setup.do
parity_open ch03

use "$cm/Tileries.dta", clear
foreach v in output labor machine {
    gen l`v' = ln(`v')
}
xtset id week

* Example 3-1: within, LSDV, demeaned regression
xtreg loutput llabor lmachine, fe
pex ex3_1_within
regress loutput i.id llabor lmachine
file write pfile "ex3_1_lsdv,llabor," %21.0g (_b[llabor]) "," %21.0g (_se[llabor]) _n
file write pfile "ex3_1_lsdv,lmachine," %21.0g (_b[lmachine]) "," %21.0g (_se[lmachine]) _n
file write pfile "ex3_1_lsdv,_N," %21.0g (e(N)) "," _n
foreach v in loutput llabor lmachine {
    bysort id: egen m_`v' = mean(`v')
    gen d_`v' = `v' - m_`v'
}
regress d_loutput d_llabor d_lmachine, noconstant
pex ex3_1_lm_within

xtreg loutput llabor lmachine, re
pex ex3_1_random

* two-way within, LSDV and the one-pass two-way demeaning
xtreg loutput llabor lmachine i.week, fe
file write pfile "ex3_1_within2,llabor," %21.0g (_b[llabor]) "," %21.0g (_se[llabor]) _n
file write pfile "ex3_1_within2,lmachine," %21.0g (_b[lmachine]) "," %21.0g (_se[lmachine]) _n
file write pfile "ex3_1_within2,_N," %21.0g (e(N)) "," _n
regress loutput i.id i.week llabor lmachine
file write pfile "ex3_1_lsdv2,llabor," %21.0g (_b[llabor]) "," %21.0g (_se[llabor]) _n
file write pfile "ex3_1_lsdv2,lmachine," %21.0g (_b[lmachine]) "," %21.0g (_se[lmachine]) _n
file write pfile "ex3_1_lsdv2,_N," %21.0g (e(N)) "," _n
foreach v in loutput llabor lmachine {
    bysort week: egen t_`v' = mean(`v')
    summarize `v', meanonly
    gen dd_`v' = `v' - m_`v' - t_`v' + r(mean)
}
regress dd_loutput dd_llabor dd_lmachine, noconstant
pex ex3_1_lm_within2
parity_close
