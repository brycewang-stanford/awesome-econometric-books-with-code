* Ding, Chapter 18 -- Stata reference run: the doubly robust estimator under
* sensitivity parameters (e1, e0) on a 9 x 9 grid, NHANES school-meal data.
clear all
do dn_setup.do
parity_open ch18
use "$dd/nhanes_bmi.dta", clear
local xs age ChildSex black mexam pir200_plus WIC Food_Stamp fsdchbi AnyIns RefSex RefAge
foreach v of local xs {
    quietly summarize `v'
    quietly replace `v' = (`v' - r(mean)) / r(sd)
}
rename School_meal z
rename BMI y
logit z `xs'
predict double e, pr
regress y `xs' if z == 1
predict double m1
regress y `xs' if z == 0
predict double m0
mata:
z = st_data(., "z"); y = st_data(., "y"); e = st_data(., "e"); m1 = st_data(., "m1"); m0 = st_data(., "m0")
eps = (1/2, 1/1.7, 1/1.5, 1/1.3, 1, 1.3, 1.5, 1.7, 2)
G = J(9, 9, .); C = J(9, 9, .)
for (i = 1; i <= 9; i++) {
    for (j = 1; j <= 9; j++) {
        w1 = e + (1 :- e) / eps[i]; w0 = (e * eps[j]) + (1 :- e)
        ht = mean(z :* y :* w1 :/ e) - mean((1 :- z) :* y :* w0 :/ (1 :- e))
        G[i, j] = ht + mean((z - e) :* ((m1 :/ e) / eps[i] + (m0 * eps[j]) :/ (1 :- e)))
        C[i, j] = ht - mean((z - e) :* ((m1 :/ e) / eps[i] + (m0 * eps[j]) :/ (1 :- e)))
    }
}
st_matrix("G", G); st_matrix("C", C)
end
matrix list G, format(%6.2f)
* the book's code (G) and the corrected sign of the augmentation term (C)
foreach M in G C {
    local args
    forvalues k = 1/81 {
        local i = ceil(`k' / 9)
        local j = `k' - 9 * (`i' - 1)
        local args `args' g`k' `M'[`i',`j']
    }
    local tag = cond("`M'" == "G", "", "_corrected")
    pnum sec18_3_dr_grid`tag' `args'
}
parity_close
