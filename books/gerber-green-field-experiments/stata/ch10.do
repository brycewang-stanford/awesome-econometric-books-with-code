* Gerber and Green, Field Experiments, Chapter 10 (ch10.do).
* Run ../ch10_mediation.py first: it writes the 924 assignments.
clear all
do gg_setup.do
parity_open ch10

clear
input y0m0 y1m0 y0m1 y1m1 m0 m1
0 0 0 0 0 0
0 0 0 0 0 1
0 0 0 0 1 1
0 1 0 1 0 0
0 1 0 1 0 1
0 1 0 1 1 1
1 0 1 1 0 0
1 0 1 1 0 1
1 0 1 1 1 1
0 1 1 1 0 0
0 1 1 1 0 1
0 1 1 1 1 1
end
foreach v in y0m0 y1m0 y0m1 y1m1 m0 m1 {
    quietly summarize `v'
    local mu_`v' = r(mean)
}

pnum ex10_3_po y0m0 `mu_y0m0' y1m0 `mu_y1m0' y0m1 `mu_y0m1' y1m1 `mu_y1m1' m0 `mu_m0' m1 `mu_m1'

preserve
import delimited using "$sim/ch10_perms.csv", clear
mata: P = st_data(., .)
restore
mata: st_local("R", strofreal(rows(P)))
gen z = .
gen m = .
gen y = .
foreach s in ymz_cons ymz_m ymz_z yz_cons yz_z mz_cons mz_z {
    local s_`s' = 0
}
local n_ymz = 0
forvalues r = 1/`R' {
    mata: st_store(., "z", P[`r', .]')
    quietly replace m = m0 * (1 - z) + m1 * z
    quietly replace y = y0m0 * (1 - z) * (1 - m) + y1m0 * z * (1 - m) + y0m1 * (1 - z) * m + y1m1 * z * m
    quietly regress y m z
    if e(rank) == 3 {
        local s_ymz_cons = `s_ymz_cons' + _b[_cons]
        local s_ymz_m = `s_ymz_m' + _b[m]
        local s_ymz_z = `s_ymz_z' + _b[z]
        local ++n_ymz
    }
    quietly regress y z
    local s_yz_cons = `s_yz_cons' + _b[_cons]
    local s_yz_z = `s_yz_z' + _b[z]
    quietly regress m z
    local s_mz_cons = `s_mz_cons' + _b[_cons]
    local s_mz_z = `s_mz_z' + _b[z]
}
display "`R' assignments, `n_ymz' with M and Z separable"
pnum ex10_3_avg_ymz n `n_ymz' b_cons `s_ymz_cons'/`n_ymz' b_m `s_ymz_m'/`n_ymz' b_z `s_ymz_z'/`n_ymz'
pnum ex10_3_avg_yz b_cons `s_yz_cons'/`R' b_z `s_yz_z'/`R'
pnum ex10_3_avg_mz b_cons `s_mz_cons'/`R' b_z `s_mz_z'/`R'

parity_close
