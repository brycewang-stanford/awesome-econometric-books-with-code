* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Chapter 13: two control groups, evidence factors (ch13.do).  The Mata
* functions are in itos_setup.do.
clear all
do itos_setup.do
parity_open ch13

local wr "pval dev stat ex var"
local ef "p p1 p2 f1_pval f1_dev f1_stat f1_ex f1_var f2_pval f2_dev f2_stat f2_ex f2_var"

import delimited using "$csv/bingeM.csv", clear asdouble
mata: y = colshape(st_data(., "bpcombined"), 3)
* wgtRank's default weighting is u868
mata: st_matrix("R", itos_wr(y, itos_phi(itos_range(y), "u868"), 2, J(1, 0, .), 0))
pvec ex13_1_wr R `wr'
pnum ex13_1_amplify a2_3 (2*3-1)/(3-2)

* Table 13.2: ef2C(y, gamma=2, upsilon=2, m1=c(6,6), range=TRUE, scores=1:3)
mata: st_matrix("R", itos_ef2c(y, 2, 2, .2, (8,8), (6,6), (8,8), (1,2,3), 1))
pvec ex13_2_ef R `ef'
matrix T2 = R
* Table 13.3: ef2C(y, gamma=2, upsilon=2.3, m1=c(6,8), range=FALSE, scores=c(1,2,5))
mata: st_matrix("R", itos_ef2c(y, 2, 2.3, .2, (8,8), (6,8), (8,8), (1,2,5), 0))
pvec ex13_3_ef R `ef'
mata: st_matrix("R", (itos_truncp(st_matrix("T2")[2..3], .2), itos_truncp(st_matrix("T2")[2..3], 1), itos_truncp(st_matrix("T2")[2..3], .1)))
pvec ex13_4_tprod R t02 t1 t01

* aBP: diastolic and systolic, each divided by the median absolute
* within-block difference, added
import delimited using "$csv/aBP.csv", clear asdouble
mata:
real colvector pdiff(real matrix m) return((m[., 1] - m[., 2]) \ (m[., 1] - m[., 3]) \ (m[., 2] - m[., 3]))
real scalar med(real colvector v)
{
    real colvector s
    real scalar n
    s = sort(v, 1); n = rows(s)
    return(mod(n, 2) ? s[(n + 1) / 2] : (s[n / 2] + s[n / 2 + 1]) / 2)
}
yD = colshape(st_data(., "bpdiastolic"), 3)
yS = colshape(st_data(., "bpsystolic"), 3)
ya = yD / med(abs(pdiff(yD))) + yS / med(abs(pdiff(yS)))
end
* ef2C defaults: m = (8,8), m1 = (7,8), m2 = (8,8), range = FALSE, scores = (1,2,5)
local k = 0
foreach c in "2.3 1.45 .2" "2.6 1.7 .2" "2.6 1.7 1" "2.6 1.7 .1" "2.5 1.6 .2" "2.5 1.6 .1" {
    local ++k
    tokenize `c'
    mata: st_matrix("R", itos_ef2c(ya, `1', `2', `3', (8,8), (7,8), (8,8), (1,2,5), 0))
    pvec ex13_4_ef`k' R `ef'
}
* dwgtRank
mata: st_matrix("R", itos_dwgtrank(ya[., (3,2,1)], 1.45, 8, 8, 8, 1, (1,2,5), 0))
pvec ex13_4_dw1 R `wr'
mata: st_matrix("R", itos_dwgtrank(ya[., (3,2,1)], 1.45, 1, 1, 1, 1, (1,2,3), 1))
pvec ex13_4_dw2 R `wr'
mata: st_matrix("R", itos_dwgtrank(ya[., (1,2)], 2.3, 8, 7, 8, 0, J(1, 0, .), 1))
pvec ex13_4_dw3 R `wr'

* Wilcoxon signed-rank tests of the pairwise differences
mata:
M = (yD, yS, ya)
end
clear
mata: st_addobs(rows(M)); (void) st_addvar("double", ("D1","D2","D3","S1","S2","S3","C1","C2","C3")); st_store(., ., M)
foreach v in D S C {
    foreach ab in 12 13 23 {
        local a = substr("`ab'", 1, 1)
        local b = substr("`ab'", 2, 1)
        quietly signrank `v'`a' = `v'`b'
        pnum ex13_5_wx `v'`ab'_z r(z) `v'`ab'_p 2*normal(-abs(r(z)))
    }
}

parity_close
