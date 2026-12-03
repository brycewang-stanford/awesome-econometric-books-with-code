* CORE Doing Economics, Project 12 -- the Hong Kong cash handout (ch12.do).
clear all
do ce_setup.do
parity_open ch12

* real incomes, rows 85th, 75th, 50th, 25th, 15th; columns B-I are 2009-2016
import excel using "$ce/doing-economics-project-12-datafile.xlsx", cellrange(A14:I18) clear
rename (B-I) (y#), addnumber(2009)
* order 15th, 25th, 50th, 75th, 85th, after a zero-income group
gen order = 6 - _n
set obs 6
foreach v of varlist y* {
    replace `v' = 0 in 6
}
replace order = 0 in 6
sort order
gen hh = 15 in 1
replace hh = 10 in 2
replace hh = 25 in 3/4
replace hh = 10 in 5
replace hh = 15 in 6
gen double i2011 = y2011*hh
gen double i2012 = (y2012 + 6000)*hh
egen double t2011 = total(i2011)
egen double t2012 = total(i2012)
gen double s2011 = 100*sum(i2011)/t2011
gen double s2012 = 100*sum(i2012)/t2012
local k = 0
forvalues i = 1/6 {
    foreach v in s2011 s2012 {
        local ++k
        file write pfile "sec12_1_shares,s`k'," %21.0g (`v'[`i']) ",0" _n
    }
}
* Gini of the 100 households (plug-in formula)
keep y2011 y2012 y2013 hh
replace y2012 = y2012 + 6000
expand hh
* sum over pairs |xi - xj| / (2 n^2 mean) = 2 sum(i x_(i))/(n sum x) - (n + 1)/n
foreach y in 2011 2012 2013 {
    sort y`y'
    gen double ix = _n*y`y'
    quietly summarize ix
    scalar sc_ix = r(sum)
    quietly summarize y`y'
    scalar g`y' = 2*sc_ix/(r(N)*r(sum)) - (r(N) + 1)/r(N)
    drop ix
}
pnum sec12_1_gini g2011 g2011 g2012 g2012 g2013 g2013

* real incomes from the nominal table
import excel using "$ce/doing-economics-project-12-datafile.xlsx", cellrange(A4:I8) clear
local k = 0
forvalues i = 1/5 {
    local j = 0
    foreach c in B C D E F G H I {
        local ++j
        local p : word `j' of 1 1.024 1.078 1.122 1.171 1.222 1.259 1.289
        local ++k
        file write pfile "sec12_1_real,r`k'," %21.0g (`c'[`i']/`p') ",0" _n
    }
}

parity_close
