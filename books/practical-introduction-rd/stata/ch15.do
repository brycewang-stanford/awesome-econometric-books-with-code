* Extensions (2024), Section 5: multi-cutoff RD designs -- Stata reference
* run of the authors' CIT_2024_CUP_multicutoff.do (Ser Pilo Paga, three
* SISBEN cutoffs).
clear all
do cit_setup.do
parity_open ch15
use "$cit/CIT_2024_CUP_multicutoff.dta", clear

* Figure 15a  rdplot at one cutoff
rdplot spadies_any sisben_score if cutoff == -57.21, c(-57.21) p(1) hide
prplot sec15_15_figa

* Figure 15b  rdmcplot with half the optimal number of bins at each cutoff
local i = 1
foreach c in -57.21 -56.32 -40.75 {
    rdplot spadies_any sisben_score if cutoff == `c', c(`c') p(1) hide
    prplot sec15_15_figb_c`i'
    local nb_l`i' = ceil(e(J_star_l) / 2)
    local nb_r`i' = ceil(e(J_star_r) / 2)
    psc sec15_15_figb_nb`i' `nb_l`i'' + 1000 * `nb_r`i''
    local ++i
}

* Snippet 28  rdrobust at the first cutoff
rdrobust spadies_any sisben_score if cutoff == -57.21, c(-57.21)
prd ex15_28

* Snippets 29, 31  rdmc at the three cutoffs, and its weights
rdmc spadies_any sisben_score, c(cutoff)
prmc ex15_29
tempname W
matrix `W' = e(weights)
forvalues j = 1/3 {
    psc ex15_31_w`j' `W'[1, `j']
}
psc ex15_31 e(coefs)[1,1] * e(weights)[1,1] + e(coefs)[1,2] * e(weights)[1,2] + e(coefs)[1,3] * e(weights)[1,3]

* Snippet 30  rdrobust on the normalized score
gen double xnorm = .
replace xnorm = sisben_score + 57.21 if sisben_area == 1
replace xnorm = sisben_score + 56.32 if sisben_area == 2
replace xnorm = sisben_score + 40.75 if sisben_area == 3
rdrobust spadies_any xnorm, c(0)
prd ex15_30

* Snippet 32  Testing the difference between the effects at cutoffs 1 and 2
rdmc spadies_any sisben_score, c(cutoff)
matrix b = e(b)
matrix V = e(V)
local dif = b[1,1] - b[1,2]
local dif_se = sqrt(V[1,1] + V[2,2])
psc ex15_32 `dif'
psc ex15_32_se `dif_se'
psc ex15_32_p 2 * normal(-abs(`dif' / `dif_se'))
parity_close
