* Ding, A First Course in Causal Inference, Chapter 1 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch01

use "$dd/cps1re74.dta", clear
generate double u74 = re74 == 0
generate double u75 = re75 == 0
regress re78 treat age educ black hispan married nodegree re74 re75 u74 u75
pex sec1_2_all
regress re78 treat
pex sec1_2_treat

use "$dd/resume.dta", clear
tabulate race call, exact chi2
pnum sec1_2_resume chi2 r(chi2) p_fisher r(p_exact)

capture program drop rdiff
program define rdiff, rclass
    syntax [if]
    marksample touse
    * risk difference (men - women), Pearson and Yates-corrected chi2 p-values
    tempname o
    quietly tabulate male admit [fweight = Freq] if `touse', chi2 matcell(`o')
    return scalar p = r(p)
    local n = r(N)
    local yates = 0
    forvalues i = 1/2 {
        forvalues j = 1/2 {
            local e = (`o'[`i',1] + `o'[`i',2]) * (`o'[1,`j'] + `o'[2,`j']) / `n'
            local yates = `yates' + max(abs(`o'[`i',`j'] - `e') - 0.5, 0)^2 / `e'
        }
    }
    return scalar p_yates = chi2tail(1, `yates')
    * rows male = 0, 1; columns admit = 0, 1
    return scalar diff = `o'[2,2] / (`o'[2,1] + `o'[2,2]) - `o'[1,2] / (`o'[1,1] + `o'[1,2])
end

use "$dd/UCBAdmissions.dta", clear
generate male = Gender == "Male"
generate admit = Admit == "Admitted"
rdiff
pnum sec1_4_overall diff r(diff) p r(p) p_yates r(p_yates)
local d
local p
local py
local j = 0
foreach dept in A B C D E F {
    local ++j
    rdiff if Dept == "`dept'"
    local d `d' d`j' `r(diff)'
    local p `p' p`j' `r(p)'
    local py `py' p`j' `r(p_yates)'
}
pnum sec1_4_dept_diff `d'
pnum sec1_4_dept_p `p'
pnum sec1_4_dept_p_yates `py'

parity_close
