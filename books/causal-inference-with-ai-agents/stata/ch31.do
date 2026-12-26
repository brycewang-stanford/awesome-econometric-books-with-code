* Chapter 31. The Garden of Forking Paths at Machine Speed
* https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html
* Run from the book's folder.
cd data/ch31

* --- Specification curves ---
* the same file, written from Python with panel.to_stata("null_panel.dta", write_index=False)
use null_panel.dta, clear
reghdfe y treat x1 x2, absorb(unit year) vce(cluster unit)

tempname memhold
tempfile results
postfile `memhold' str8 outcome str14 fe str12 vce str5 sample b p using `results'
foreach y in y y_alt y_rate {
    foreach fe in "unit year" "region year" "unit" {
        foreach v in "robust" "cluster unit" {
            foreach s in "all" "late" {
                local cond = cond("`s'" == "late", "if year >= 2010", "")
                quietly reghdfe `y' treat x1 x2 `cond', absorb(`fe') vce(`v')
                post `memhold' ("`y'") ("`fe'") ("`v'") ("`s'") (_b[treat]) ///
                    (2 * ttail(e(df_r), abs(_b[treat] / _se[treat])))
            }
        }
    }
}
postclose `memhold'
use `results', clear
count if p < .05
gsort p
list in 1/6, noobs sep(0)

use null_panel.dta, clear
estimates clear
local i = 0
foreach y in y y_alt y_rate {
    foreach fe in "unit year" "region year" "unit" {
        foreach v in "robust" "cluster unit" {
            foreach s in "all" "late" {
                local cond = cond("`s'" == "late", "if year >= 2010", "")
                quietly reghdfe `y' treat x1 x2 `cond', absorb(`fe') vce(`v')
                estadd scalar clustered = ("`v'" == "cluster unit")
                estadd scalar unit_fe = strpos("`fe'", "unit") > 0
                estadd scalar late = ("`s'" == "late")
                local ++i
                estimates store spec`i'
            }
        }
    }
}
speccurve, param(treat) panel(clustered unit_fe late)

* --- Cheaper corrections, and what they assume ---
use null_panel.dta, clear
rwolf y y_alt y_rate, indepvar(treat) controls(x1 x2) vce(cluster unit) cluster(unit) reps(1000) seed(31)
