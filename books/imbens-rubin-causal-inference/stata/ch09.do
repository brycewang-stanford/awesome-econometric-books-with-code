* Imbens and Rubin, chapter 9 -- Stata reference run for ch09_stratified.py
clear all
do ir_setup.do
parity_open ch09

import delimited using "$ird/STAR_Imbens_Rubin_Chap9.csv", clear asdouble
rename schoolid schoolID
rename w W
rename y Y

* stratified Neyman estimator
quietly count
local N = _N
local tau = 0
local var = 0
levelsof schoolID, local(schools)
foreach j of local schools {
    quietly summarize Y if schoolID == `j' & W == 1
    local m1 = r(mean)
    local v1 = r(Var) / r(N)
    local n1 = r(N)
    quietly summarize Y if schoolID == `j' & W == 0
    local w = (`n1' + r(N)) / `N'
    local tau = `tau' + `w' * (`m1' - r(mean))
    local var = `var' + `w'^2 * (`v1' + r(Var) / r(N))
}
pest ex9_1_neyman `tau' sqrt(`var')

* Fisher exact p-values, 5,000 within-school assignments
capture program drop stardm
program define stardm, rclass
    quietly summarize Y if W == 1
    local m1 = r(mean)
    quietly summarize Y if W == 0
    return scalar dm = `m1' - r(mean)
    quietly regress Y W i.schoolID
    return scalar b = _b[W]
end
capture program drop starfep
program define starfep
    args id s seed
    stardm
    local obs = r(`s')
    preserve
    set seed `seed'
    tempfile perm
    quietly permute W T=r(`s'), reps(5000) strata(schoolID) nodots saving(`perm'): stardm
    use `perm', clear
    quietly count if abs(T) >= abs(`obs') - 1e-10 * max(1, abs(`obs'))
    psc `id' r(N) / _N
    restore
end
starfep ex9_2_fep dm 9
stardm
psc ex9_3_stat r(b)
starfep ex9_3_fep_ols b 10

regress Y i.schoolID W, vce(robust)
pex ex9_4_reg_fe

parity_close
