* Kleiber and Zeileis, Chapter 2 -- basics, exploratory data analysis (ch02.do).
clear all
do kz_setup.do
parity_open ch02

* R's type-7 quantile: x[j] + (h - j) (x[j+1] - x[j]), h = (n - 1) p + 1
capture program drop q7
program define q7, rclass
    args v p
    preserve
    quietly keep if !missing(`v')
    sort `v'
    local h = (_N - 1)*`p' + 1
    local j = floor(`h')
    local k = min(`j' + 1, _N)
    return scalar q = `v'[`j'] + (`h' - `j')*(`v'[`k'] - `v'[`j'])
    restore
end

kzload CPS1985
gen lwage = log(wage)
quietly summarize wage
local mean = r(mean)
local var = r(Var)
local sd = r(sd)
local mn = r(min)
local mx = r(max)
q7 wage 0.25
local q1 = r(q)
q7 wage 0.5
local md = r(q)
q7 wage 0.75
local q3 = r(q)
pnum sec2_8_wage min `mn' q1 `q1' median `md' mean `mean' q3 `q3' max `mx' var `var' sd `sd'

* occupation, in the order of the R factor levels
local occs worker technical services office sales management
local nn = _N
foreach o of local occs {
    quietly count if occupation == "`o'"
    file write pfile "sec2_8_occupation,n_`o'," %21.0g (r(N)) ",0" _n
}
foreach o of local occs {
    quietly count if occupation == "`o'"
    file write pfile "sec2_8_occupation,p_`o'," %21.0g (r(N)/`nn') ",0" _n
}
tabulate gender occupation
foreach g in male female {
    foreach o of local occs {
        quietly count if gender == "`g'" & occupation == "`o'"
        file write pfile "sec2_8_xtabs,`g'_`o'," %21.0g (r(N)) ",0" _n
    }
}

correlate lwage education
local rp = r(rho)
spearman lwage education
local rs = r(rho)
pnum sec2_8_cor pearson `rp' spearman `rs'

gen female = gender == "female"
quietly summarize lwage if female == 0
local m0 = r(mean)
quietly summarize lwage if female == 1
pnum sec2_8_tapply male `m0' female r(mean)
parity_close
