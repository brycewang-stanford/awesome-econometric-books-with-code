* Gerber and Green, Field Experiments, Chapter 4 (ch04.do).
* Run ../ch04_covariates_blocking.py first: it writes the assignment files.
clear all
do gg_setup.do
parity_open ch04

* Figures 4.1 and 4.2
use "$data/GerberGreenBook_Chapter4_Simulated_TeacherOutput.dta", clear
quietly summarize diffinmean
local m1 = r(mean)
local s1 = r(sd)
quietly summarize diffinchangemeans
pnum ex4_1_sd mean_dim `m1' sd_dim `s1' mean_did r(mean) sd_did r(sd)
use "$data/GerberGreenBook_Chapter4_Simulated_Teacheroutputblock.dta", clear
quietly summarize diffinmean
local sb = r(sd)
use "$data/GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak.dta", clear
quietly summarize diffinmean
local sw = r(sd)
pnum ex4_2_sd simple `s1' block_strong `sb' block_weak `sw'

* Figure 4.3 (Table 4.2)
clear
input Y1 Y0 Xweak blockvar Z
5 5 25 1 0
15 5 12 1 1
12 6 25 1 0
19 9 27 1 1
17 10 10 1 0
18 11 24 3 0
24 12 21 1 1
11 13 25 1 1
16 14 35 1 1
25 19 28 1 1
18 20 41 1 1
21 20 38 3 0
17 20 30 1 0
24 21 20 1 1
27 24 24 1 0
26 25 26 1 1
30 27 22 1 1
37 27 34 1 0
43 30 37 3 1
39 32 21 3 0
36 32 40 1 0
27 32 34 1 1
33 32 36 1 0
37 35 37 2 1
48 35 48 2 0
39 37 46 3 1
42 38 25 1 1
37 38 21 1 1
53 41 19 1 0
50 42 44 2 0
51 43 50 2 1
43 44 48 2 0
55 45 46 1 0
49 47 47 1 1
48 48 47 1 1
52 51 39 2 1
59 52 50 2 0
52 52 46 2 1
55 57 54 2 1
63 62 42 2 0
end
gen long id = _n
gen double Y = Y0 * (1 - Z) + Y1 * Z
bysort blockvar: egen double prob = mean(Z)
gen double w = Z / prob + (1 - Z) / (1 - prob)
sort id
regress Y Z Xweak [aw=w]
pex ex4_3_lm_w
local ate = _b[Z]
regress Y i.blockvar Z Xweak
pex ex4_3_lm_block
regress Y i.blockvar Z Xweak [aw=w]
pex ex4_3_lm_block_w

mata:
y = st_data(., "Y"); y0 = st_data(., "Y0"); y1 = st_data(., "Y1")
x = st_data(., "Xweak"); p = st_data(., "prob")
real scalar ipw(real colvector yy, real colvector d, real colvector x, real colvector p) {
    real colvector w
    real matrix X
    w = d :/ p + (1 :- d) :/ (1 :- p)
    X = (J(rows(d), 1, 1), d, x)
    return((invsym(X' * (X :* w)) * (X' * (yy :* w)))[2])
}
end
* the true standard error over 1,000 shared blocked assignments
import delimited using "$sim/ch04_perms.csv", clear
mata:
P = st_data(., .)
est = J(cols(P), 1, .)
for (j = 1; j <= cols(P); j++) {
    d = P[., j]
    est[j] = ipw(y0 :* (1 :- d) + y1 :* d, d, x, p)
}
st_numscalar("mu", mean(est)); st_numscalar("se", sqrt(variance(est)))
end
pnum ex4_3_true_se mean mu se se
* the randomization p-value under the sharp null (Stata's own 10,000 draws)
import delimited using "$sim/ch04_ri_draws.csv", clear
mata:
V = st_data(., .)
ate = strtoreal(st_local("ate"))
est = J(rows(V), 1, .)
for (j = 1; j <= rows(V); j++) est[j] = ipw(y, V[j, .]', x, p)
tol = 1e-12 * max((1, abs(ate)))
st_numscalar("p2", mean(abs(est) :>= abs(ate) - tol))
end
psc ex4_3_ri p2

parity_close
