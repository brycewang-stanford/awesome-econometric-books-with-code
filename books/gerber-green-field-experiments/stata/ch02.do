* Gerber and Green, Field Experiments, Chapter 2 (ch02.do).
* Run ../ch02_potential_outcomes.py first: it writes the assignment matrix.
clear all
do gg_setup.do
parity_open ch02

* Table 2.1
input Y0 Y1
10 15
15 15
20 30
20 15
10 20
15 15
15 30
end
gen te = Y1 - Y0
quietly summarize Y0
local m0 = r(mean)
quietly summarize Y1
local m1 = r(mean)
quietly summarize te
pnum ex2_1_ate mean_Y0 `m0' mean_Y1 `m1' ate r(mean)

* Table 2.2: the difference in means under all 21 assignments
mata: Y0 = st_data(., "Y0"); Y1 = st_data(., "Y1")
import delimited using "$sim/ch02_perms.csv", clear
mata:
P = st_data(., .)
n1 = colsum(P); n0 = rows(P) :- n1
est = (Y1' * P) :/ n1 - (Y0' * (1 :- P)) :/ n0
st_numscalar("k", cols(est)); st_numscalar("mu", mean(est'))
st_numscalar("sd", sqrt(variance(est'))); st_numscalar("lo", min(est)); st_numscalar("hi", max(est))
st_numscalar("pos", mean((est :> 0)'))
end
pnum ex2_2_dist n k mean mu sd sd min lo max hi share_pos pos

parity_close
