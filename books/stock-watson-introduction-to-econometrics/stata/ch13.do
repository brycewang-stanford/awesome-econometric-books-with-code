* Stock and Watson 4e, Chapter 13 -- Project STAR (ch13.do).
clear all
do sw_setup.do
parity_open ch13

use "$sw/star_sw.dta", clear
foreach g in k 1 2 3 {
    local s = cond("`g'" == "k", "stark", "star`g'")
    local sch = cond("`g'" == "k", "schidkn", "schid`g'n")
    preserve
    keep if `s' == 1
    psum sec13_1_g`g'_summ tscore`g' sc`g' ra`g'
    regress tscore`g' sc`g' ra`g', vce(robust)
    pex sec13_1_g`g'_robust
    regress tscore`g' sc`g' ra`g', vce(cluster `sch')
    pex sec13_1_g`g'_cluster
    summarize tscore`g'
    gen ts_std = tscore`g'/r(sd)
    regress ts_std sc`g' ra`g', vce(cluster `sch')
    pex sec13_1_g`g'_std
    restore
}

keep if stark == 1
regress tscorek sck rak, vce(cluster schidkn)
pex sec13_2_c1
pnum sec13_2_c1_fit r2a e(r2_a)
regress tscorek sck rak totexpk, vce(cluster schidkn)
pex sec13_2_c2
pnum sec13_2_c2_fit r2a e(r2_a)
xtset schidkn
xtreg tscorek sck rak totexpk, fe vce(cluster schidkn)
pex sec13_2_c3
xtreg tscorek sck rak totexpk boy freelunk black other, fe vce(cluster schidkn)
pex sec13_2_c4

parity_close
