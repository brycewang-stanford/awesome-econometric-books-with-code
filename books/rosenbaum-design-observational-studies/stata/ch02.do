* Rosenbaum, Design of Observational Studies, Chapter 2 (NSW experiment).
* Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch02

import delimited using "$csv/NSW.csv", clear asdouble
list id z age edu re74 re75 re78 if inlist(id, 15, 37, 46, 151, 181)
local s
foreach i in 15 37 46 151 181 {
    forvalues t = 0/1 {
        summarize re78 if id == `i' & z == `t', meanonly
        local s `s' re78_`i'_`t' `=r(mean)'
    }
}
pnum ex2_2_tab `s'

pairdiff re78 z dif
signrank dif = 0
psc ex2_7_signrank r(z)
psc ex2_7_sumpos r(sum_pos)
rbounds dif, gamma(1)
prb ex2_7_hl
drop if dif == 0
rbounds dif, gamma(1)
prb ex2_7_hl_nz
parity_close
