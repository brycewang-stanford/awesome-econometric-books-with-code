* Guo and Fraser, Propensity Score Analysis, Chapter 6 (Section 6.5.2).
clear all
do gf_setup.do
parity_open ch06

use "$psa/ch6/sur_subclass", clear
local ps married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A sexual provide supervis other ra cidi cgneed
local blc married educ pov employ open race chdage cgage CRA47A mental arrest PSH17A maltx ra cidi cgneed
logit aodserv `ps'
pex sec6_5_2_logit
predict ps3
tempfile s1
save `s1'

* program nd
foreach v of local ps {
    quietly sum `v' if aodserv==1
    local x1 = r(mean)
    local s1v = r(sd)
    quietly sum `v' if aodserv==0
    pnum sec6_5_2_nd nd_`v' (`x1'-r(mean))/sqrt(`s1v'^2+r(sd)^2)
}
pchi2 sec6_5_2_chi2 aodserv `blc'
foreach q in 20 40 60 80 {
    use `s1', clear
    collapse (p`q') p=ps3
    pnum sec6_5_2_quint p`q' p[1]
}
local lo1 -1
local hi1 .0121536
local lo2 .0121536
local hi2 .0216452
local lo3 .0216452
local hi3 .0440495
local lo4 .0440495
local hi4 .1421116
local lo5 .1421116
local hi5 2
forvalues k = 1/5 {
    use `s1', clear
    keep if ps3 > `lo`k'' & ps3 <= `hi`k''
    pchi2 sec6_5_2_bal_sub aodserv `blc', tag(_s`k')
}

* program overlap (cumulative drops, as in the book)
use `s1', clear
forvalues j = 1/100 {
    local i = `j'/1000
    quietly drop if ps3 <= `i'
    quietly drop if ps3 >= 1-`i'
    tempvar x
    quietly gen double `x' = 1/(ps3*(1-ps3))
    quietly sum `x'
    local part1 = 2*(r(sum)/r(N))
    local part2 = 1/(`i'*(1-`i'))
    drop `x'
    if `part1' > `part2' {
        local alpha `i'
        continue, break
    }
}
use `s1', clear
drop if ps3 < .079 | ps3 > .921
pnum sec6_5_2_crump cutoff `alpha' part1 `part1' part2 `part2' n_trim _N deleted 2723-_N
tempfile s2
save `s2'
foreach q in 20 40 60 80 {
    use `s2', clear
    collapse (p`q') p=ps3
    pnum sec6_5_2_quint_trim p`q' p[1]
}
local hi1 .1146158
local lo2 .1146158
local hi2 .1902192
local lo3 .1902192
local hi3 .3173275
local lo4 .3173275
local hi4 .5473825
local lo5 .5473825
local cox aodserv married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam chdage1 chdage2 chdage3 CRA47A
local N = 0
forvalues k = 1/5 {
    use `s2', clear
    keep if ps3 > `lo`k'' & ps3 <= `hi`k''
    pchi2 sec6_5_2_bal_sub_t aodserv `blc', tag(_s`k')
    stset durm, failure(rrpt==1)
    stcox `cox', nohr efron
    pex sec6_5_2_cox_s`k'
    local n`k' = e(N)
    local b`k' = _b[aodserv]
    local v`k' = _se[aodserv]^2
    local N = `N' + e(N)
}
local eff = 0
local var = 0
forvalues k = 1/5 {
    local eff = `eff' + (`n`k''/`N')*`b`k''
    local var = `var' + (`n`k''/`N')^2*`v`k''
}
pnum sec6_5_2_cox_agg effect `eff' se sqrt(`var') hr exp(`eff') z `eff'/sqrt(`var')
use `s1', clear
stset durm, failure(rrpt==1)
stcox `cox', nohr efron
pex sec6_5_2_cox_full
parity_close
