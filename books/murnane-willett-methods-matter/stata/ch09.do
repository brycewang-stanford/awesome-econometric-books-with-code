* Murnane and Willett, Methods Matter, Chapter 9 (UCLA's page: original/stata/ch09.txt).
* The saved page lost every "<" condition (HTML stripping): "if size>=36 & size" is
* "if size>=36 & size<=41"; the upper bounds are recovered from the printed N.
* Needs rdrobust (SSC) for the optional ex9_6.
clear all
do mw_setup.do
parity_open ch09

use "$dd/ch9_angrist.dta", clear
psumm ex9_1_sum read size intended_classize observed_classize
forvalues s = 36/46 {
    quietly summarize read if size == `s'
    local n = r(N)
    local m = r(mean)
    local sd = r(sd)
    quietly summarize intended_classize if size == `s'
    local ic = r(mean)
    quietly summarize observed_classize if size == `s'
    pnum ex9_1_table n`s' `n' int`s' `ic' obs`s' r(mean) read`s' `m' sd`s' `sd'
}

gen small = 0 if size < 41
replace small = 1 if size >= 41
ttest read if size == 40 | size == 41, by(small)
pttest ex9_2_ttest

preserve
keep if size >= 38 & size <= 41
recode size (38=1) (39=2) (40=3) (41=4), into(group)
forvalues g = 1/4 {
    quietly summarize read if group == `g'
    pnum ex9_3_tab n`g' r(N) mean`g' r(mean) var`g' r(Var)
}
recode group (1 3=0) (2 4=1), into(larger)
recode group (1 2=0) (3 4=1), into(first)
gen first_by_larger = first*larger
regress read first larger first_by_larger
pex ex9_4
restore

gen csize = size - 41
foreach w in 36_41 36_46 35_47 34_48 33_49 32_50 31_51 30_52 29_53 {
    gettoken lo hi : w, parse("_")
    local hi = subinstr("`hi'", "_", "", .)
    regress read csize small if size >= `lo' & size <= `hi'
    pex ex9_5_w`w'
}

rdrobust read size, c(41)
pnum ex9_6_rdrobust conv e(tau_cl) se_conv e(se_tau_cl) bc e(tau_bc) se_rb e(se_tau_rb) h e(h_l) b e(b_l)

parity_close
