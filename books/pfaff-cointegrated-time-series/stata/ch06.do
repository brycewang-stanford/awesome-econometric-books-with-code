* Pfaff, Chapter 6 (listing 6-2): Zivot-Andrews tests. Needs SSC zandrews.
clear all
do pf_setup.do
parity_open ch06

import delimited using "$csv/nporg.csv", clear asdouble
tsset year
foreach m in "wgn wg_n intercept 7" "wgr wg_r both 8" {
    tokenize `m'
    preserve
    keep if !missing(`2')
    tsset year
    generate double l = log(`2')
    zandrews l, break(`3') lagmethod(input) maxlags(`4')
    pnum ex6_2_za_`1' tmin r(tmin) break_year year[r(tminobs)]
    restore
}

parity_close
