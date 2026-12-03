* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 6 -- regression models with multiple regressors (ch06.do). The
* simulated data are the ones ch06_multiple_regression.py writes to $hk/sim
* (run it first).
clear all
do hk_setup.do
parity_open ch06

import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2

quietly correlate STR score
scalar r1 = r(rho)
quietly correlate STR english
pnum sec6_1_cor STR_score r1 STR_english r(rho)
regress score STR
pex sec6_1_short
regress score STR english
pex sec6_1_long
scalar ssr = e(rss)
scalar tss = e(rss) + e(mss)
pnum sec6_3_fit SER sqrt(ssr/(420-2-1)) R2 1-ssr/tss adj_R2 1-(420-1)/(420-2-1)*ssr/tss R2_sp e(r2) adj_R2_sp e(r2_a)

gen double FracEL = english/100
regress score STR english FracEL
pex sec6_4_fracel
gen double NS = cond(STR < 12, 0, 1)
regress score computer english NS
pex sec6_4_ns

preserve
import delimited "$hk/sim/ch06_direction.csv", varnames(1) clear
tempfile dir
save `dir'
restore
merge 1:1 _n using `dir', nogenerate
encode direction, gen(dir)
* sp.regress lists the C(direction) dummies before the other terms
regress score i.dir STR english
pex sec6_4_direction

gen double PctES = 100 - english
regress score STR english PctES
pex sec6_4_pctes

import delimited "$hk/sim/ch06_first.csv", asdouble case(preserve) clear
regress Y X1 X2
pex sec6_4_first

parity_close
