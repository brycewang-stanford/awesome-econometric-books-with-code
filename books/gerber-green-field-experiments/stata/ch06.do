* Gerber and Green, Field Experiments, Chapter 6 (ch06.do).
* Table 6.5 is the authors' do-file
* (original/GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Table_6_5.do)
* with the exports added. Run ../ch06_two_sided_noncompliance.py first: it
* writes the simulated data of footnote 19.
clear all
do gg_setup.do
parity_open ch06

* Boxes 6.3-6.5
import delimited using "$data/Mullainathan_et_al_BookChapterSubset_2010.csv", clear asdouble
regress watchdps watch
pex ex6_3_itt_d
regress ochange watch
pex ex6_4_itt
ivregress 2sls ochange (watchdps = watch), small
pex ex6_5_cace

* Table 6.5
capture program drop sim65
program define sim65
    args k
    reg d z [fw=wt]
    pex ex6_5_`k'_itt_d
    reg y z [fw=wt]
    pex ex6_5_`k'_itt
    ivregress 2sls y (d = z) [fweight = wt], small
    pex ex6_5_`k'_cace
end

use "$data/GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta", clear
***Simulation 1
tab subject_type [fw=wt]
quietly count
quietly summarize wt
local n = r(sum)
local j = 0
foreach t in always-takers compliers never-takers {
    local ++j
    quietly summarize wt if subject_type == "`t'"
    local s`j' = r(sum) / `n'
    quietly summarize t [fw=wt] if subject_type == "`t'"
    local a`j' = r(mean)
}
pnum ex6_5_types n `n' at `s1' c `s2' nt `s3' ate_at `a1' ate_c `a2' ate_nt `a3'
sim65 sim1
* Box 6.6
regress y d z [fw=wt]
pex ex6_6_ols
***Simulation 2
replace wt=wt*2 if  subject_type=="always-takers" |  subject_type=="never-takers"
sim65 sim2
***Simulation 3
use "$data/GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta", clear
replace wt=25 if  subject_type=="defiers"
sim65 sim3
***Simulation 4
use "$data/GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta", clear
replace  y=y_0*(1-d)+y_1*d + 0.02*z
sim65 sim4

* Footnote 19: 2SLS of y - g0*z on x, instrument z, over a grid of g0
capture program drop ersim
program define ersim
    args id y x z
    local i = 0
    foreach g of global grid {
        local ++i
        capture drop ystar
        quietly gen double ystar = `y' - (`g') * `z'
        quietly ivregress 2sls ystar (`x' = `z'), small
        pbse `id' k`i' _b[`x'] _se[`x']
    }
end
import delimited using "$sim/ch06_ft19_sim.csv", clear asdouble
global grid ""
forvalues g = 1/20 {
    global grid "$grid `g'"
}
ersim ex6_19_sim y x z
use "$data/GerberGreenBook_Chapter6_ft19_mss_repdata.dta", clear
keep any_prio_off GPCP_g gdp_g
foreach v of varlist _all {
    quietly recast double `v'
}
drop if missing(any_prio_off, GPCP_g, gdp_g)
global grid ""
forvalues i = -200/-1 {
    global grid "$grid `=`i'/100'"
}
forvalues i = 1/200 {
    global grid "$grid `=`i'/100'"
}
ersim ex6_19_mss any_prio_off GPCP_g gdp_g

parity_close
