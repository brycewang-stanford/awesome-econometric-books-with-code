* Ruppert & Matteson, SDAFE 2e, Chapter 9 (ch09.do).
clear all
do sd_setup.do
parity_open ch09

capture program drop pvif
program define pvif
    * pvif <id> <varlist>: estat vif in the order of varlist
    gettoken id vars : 0
    quietly estat vif
    local out
    foreach v of local vars {
        forvalues i = 1/`: word count `vars'' {
            if "`r(name_`i')'" == "`v'" local out `out' vif_`v' `=r(vif_`i')'
        }
    }
    pnum `id' `out'
end

capture program drop psubset
program define psubset
    * psubset <id> <y> <x...>: best-subset search (regsubsets / leaps, nbest = 1) by
    * enumeration: for each size p the subset with the smallest RSS, its RSS, adjusted
    * R2 and Mallows' Cp = RSS / s2 - n + 2 (p + 1), s2 from the model with every x
    gettoken id 0 : 0
    gettoken y xs : 0
    local k : word count `xs'
    quietly regress `y' `xs'
    local s2 = e(rmse)^2
    local n = e(N)
    forvalues p = 1/`k' {
        local best`p' = .
    }
    forvalues m = 1/`=2^`k'-1' {
        local sub
        local p = 0
        forvalues j = 1/`k' {
            if mod(floor(`m'/2^(`j'-1)), 2) {
                local sub `sub' `: word `j' of `xs''
                local ++p
            }
        }
        quietly regress `y' `sub'
        if missing(`best`p'') | e(rss) < `best`p'' {
            local best`p' = e(rss)
            local r2a`p' = e(r2_a)
        }
    }
    local out
    forvalues p = 1/`k' {
        local out `out' rss`p' `best`p'' adjr2_`p' `r2a`p'' cp`p' `best`p''/`s2'-`n'+2*(`p'+1)
    }
    pnum `id' `out'
end

import delimited using "$csv/WeekInt.csv", clear asdouble case(preserve)
foreach v in cm10 aaa cm30 ff {
    gen double `v'_dif = `v' - `v'[_n-1]
}
drop in 1
quietly regress aaa_dif cm10_dif
pex ex9_1_aaa
local r1 = e(rss)
quietly regress aaa_dif
local r0 = e(rss)
quietly regress aaa_dif cm10_dif cm30_dif
local r2 = e(rss)
quietly regress aaa_dif ff_dif
local rf = e(rss)
quietly regress aaa_dif ff_dif cm30_dif
local rf30 = e(rss)
quietly regress aaa_dif cm10_dif cm30_dif ff_dif
pex ex9_3_aaa3
local r3 = e(rss)
pnum ex9_3_anova ss_cm10 `r0'-`r1' ss_cm30 `r1'-`r2' ss_ff `r2'-`r3' rss `r3' ss_ff_first `r0'-`rf' ss_cm30_second `rf'-`rf30' ss_cm10_last `rf30'-`r3'
quietly test cm30_dif ff_dif
psc ex9_3_f13 r(F)
quietly test ff_dif
psc ex9_3_f23 r(F)
pvif ex9_3_vif cm10_dif cm30_dif ff_dif
psubset ex9_3_subsets aaa_dif cm10_dif cm30_dif ff_dif

import delimited using "$csv/Capm.csv", clear asdouble case(preserve)
gen double rfood2 = rfood/100
gen double rmrf2 = rmrf/100
quietly regress rfood2 rmrf2
pex ex9_2_food

import delimited using "$csv/nelsonplosser.csv", clear asdouble case(preserve)
egen nmiss = rowmiss(_all)
keep if nmiss == 0
gen double dlsp = ln(sp) - ln(sp[_n-1])
gen double dgnp_r = gnp_r - gnp_r[_n-1]
gen double dgnp_pc = gnp_pc - gnp_pc[_n-1]
gen double dlip = ln(ip) - ln(ip[_n-1])
gen double dlcpi = ln(cpi) - ln(cpi[_n-1])
gen double demp = emp - emp[_n-1]
gen double dbnd = bnd - bnd[_n-1]
drop in 1
quietly regress dlsp dgnp_r dgnp_pc dlip dlcpi demp dbnd
pex ex9_4_np
pvif ex9_4_vif dgnp_r dgnp_pc dlip dlcpi demp dbnd
quietly correlate dgnp_r dgnp_pc
psc ex9_4_cor r(rho)
quietly regress dlsp dlip dbnd
pex ex9_4_np2
psubset ex9_4_leaps dlsp dgnp_r dgnp_pc dlip dlcpi demp dbnd
* the model stepAIC selects
quietly regress dlsp dgnp_r dgnp_pc dlip dbnd
pex ex9_4_step

import delimited using "$csv/USMacroG.csv", clear asdouble case(preserve)
foreach v of varlist _all {
    gen double D_`v' = `v' - `v'[_n-1]
    drop `v'
    rename D_`v' `v'
}
drop in 1
quietly regress consumption dpi cpi government unemp
pex ex9_5_macro
pvif ex9_5_vif dpi cpi government unemp
quietly estat ic
matrix S = r(S)
local a1 = S[1,5]
quietly regress consumption dpi unemp
pex ex9_5_macro2
quietly estat ic
matrix S = r(S)
psc ex9_5_daic `a1'-S[1,5]

parity_close
