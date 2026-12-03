* Facure, Chapter 25 -- Synthetic Difference-in-Differences (ch25.do).
* Reads the staggered panel written by ch25_synthetic_diff_in_diff.py.
clear all
do fb_setup.do
parity_open ch25

program define exportw
    * exportw <id> <prefix> <matrix>: one term per row of a sdid weight matrix
    * (column 1 the weight, column 2 the unit or year; the last row is the
    * adoption date)
    args id prefix mat
    tempname M
    matrix `M' = `mat'
    local r = rowsof(`M') - 1
    forvalues i = 1/`r' {
        if !missing(`M'[`i', 1]) {
            file write pfile "`id',`prefix'" (`M'[`i', 2]) "," %21.0g (`M'[`i', 1]) ",0" _n
        }
    }
end

fbcsv smoking.csv
gen byte treated = california == "True"
gen byte after = after_treatment == "True"
drop after_treatment
rename after after_treatment
gen byte treat = treated*after_treatment

regress cigsale c.after_treatment##c.treated
pex ex25_1

foreach v in treat cigsale {
    egen double ms_`v' = mean(`v'), by(state)
    egen double my_`v' = mean(`v'), by(year)
    gen double dm_`v' = `v' - ms_`v' - my_`v'
}
regress dm_cigsale dm_treat
pex ex25_2

* synthetic control
sdid cigsale state year treat, method(sc) vce(noinference)
local att = e(ATT)
file write pfile "ex25_3,att," %21.0g (`att') ",0" _n
exportw ex25_3 w e(omega)
matrix W = e(omega)
gen double sc_w = 1/38 if treated
forvalues i = 1/`=rowsof(W) - 1' {
    quietly replace sc_w = W[`i', 1] if state == W[`i', 2]
}
gen double ty_treat = treat - my_treat
gen double ty_cigsale = cigsale - my_cigsale
gen double w = sc_w + 1e-10
regress ty_cigsale ty_treat [aweight = w], noconstant
pex ex25_4

* synthetic difference-in-differences
sdid cigsale state year treat, vce(noinference)
file write pfile "ex25_5,att," %21.0g (e(ATT)) ",0" _n
exportw ex25_5 w e(omega)
exportw ex25_5 l e(lambda)
matrix W = e(omega)
matrix L = e(lambda)
gen double uw = 1 if treated
forvalues i = 1/`=rowsof(W) - 1' {
    quietly replace uw = W[`i', 1] if state == W[`i', 2]
}
gen double tw = 1/12 if after_treatment
forvalues i = 1/`=rowsof(L) - 1' {
    if !missing(L[`i', 1]) quietly replace tw = L[`i', 1] if year == L[`i', 2]
}
gen double weights = round(tw*uw, 1e-10) + 1e-10
regress cigsale c.after_treatment##c.treated [aweight = weights]
pex ex25_6

local out
forvalues y = 1989/2000 {
    quietly sdid cigsale state year treat if year < 1989 | year == `y', vce(noinference)
    local out `out' y`y' `=e(ATT)'
}
pnum ex25_7 `out'

* staggered adoption
fbcsv ch25_staggered.csv sim
sdid cigsale state year treat, vce(noinference)
pnum ex25_8 att e(ATT)

parity_close
