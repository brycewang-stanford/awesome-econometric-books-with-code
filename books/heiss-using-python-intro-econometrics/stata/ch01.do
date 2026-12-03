* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 1 --
* Stata reference run (ch01.do). Run ch01_introduction.py first: it saves
* the simulation draws that this file reads.
clear all
do hp_setup.do
parity_open ch01

pnum sec1_1_pmf_binom p1 comb(10,2)*0.2^2*0.8^8 p2 binomialp(10,2,0.2)
forvalues k = 0/10 {
    local fx `fx' fx`=`k'+1' binomialp(10,`k',0.2)
}
pnum sec1_2_pmf `fx'
pnum sec1_3_cdf p1 binomial(10,3,0.2) p2 normal(1.96)-normal(-1.96)
pnum sec1_4_quantile q_975 invnormal(0.975)
pnum sec1_5_example_b6 p1_1 normal(2/3)-normal(-2/3) p1_2 normal((6-4)/3)-normal((2-4)/3) p2 1-normal((2-4)/3)+normal((-2-4)/3)

use "$hd/affairs.dta", clear
tabulate ratemarr kids, matcell(M)
local cells
forvalues i = 1/5 {
    forvalues j = 0/1 {
        local cells `cells' n`i'_`j' M[`i',`=`j'+1']
    }
}
pnum sec1_6_descr_tables `cells'

use "$hd/ceosal1.dta", clear
summarize roe, detail
local m = r(mean)
local med = r(p50)
local s = r(sd)
correlate roe salary
pnum sec1_7_descr_stats roe_mean `m' roe_med `med' roe_s `s' roe_corr r(rho)

local a "0.1 0.05 0.025 0.01 0.005 0.001"
local cv
local cv240
forvalues j = 1/6 {
    local al : word `j' of `a'
    local cv `cv' cv`j' invttail(19,`al')
    local cv240 `cv240' cv`j' invttail(240,`al')
}
pnum sec1_8_crit_t `cv'

clear
input SR87 SR88
10 3
1 1
6 5
.45 .5
1.25 1.54
1.3 1.5
1.06 .8
3 2
8.18 .67
1.67 1.17
.98 .51
1 .5
.45 .61
5.03 6.7
8 4
9 7
18 19
.28 .2
7 5
3.97 3.83
end
generate double Change = SR88 - SR87
ci means Change
pnum sec1_9_example_c2 avgCh r(mean) se r(se) c invttail(19,0.025) lowerCI r(lb) upperCI r(ub)
ttest Change == 0
pnum sec1_12_example_c6 t_auto r(t) p_auto_half r(p)/2 p_manual t(19,r(t)) p_less r(p_l)

use "$hd/audit.dta", clear
ci means y
local m = r(mean)
local se = r(se)
pnum sec1_10_example_c3 lowerCI95 `m'-invnormal(0.975)*`se' upperCI95 `m'+invnormal(0.975)*`se' lowerCI99 `m'-invnormal(0.995)*`se' upperCI99 `m'+invnormal(0.995)*`se'
ttest y == 0
pnum sec1_11_example_c5 t_auto r(t) p_auto_half r(p)/2 t_manual `m'/`se' `cv240'
pnum sec1_13_example_c7 t_auto r(t) p_auto_half r(p)/2 p_manual t(240,r(t)) p_less r(p_l)

* Simulations: the draws of ch01_introduction.py (10,000 samples of 100)
mata:
X = hp_draws("ch01_norm", 10000, 100)
ybar = rowsum(X) :/ 100
sd = sqrt(rowsum((X :- ybar):^2) :/ 99)
t1 = (ybar :- 10) :/ (sd :/ 10)
t2 = (ybar :- 9.5) :/ (sd :/ 10)
p1 = 2 :* ttail(99, abs(t1))
p2 = 2 :* ttail(99, abs(t2))
st_numscalar("e1", ybar[1]); st_numscalar("e2", ybar[2]); st_numscalar("e3", ybar[3])
st_numscalar("mb", mean(ybar)); st_numscalar("vb", variance(ybar))
st_numscalar("c1", sum(p1 :<= 0.05)); st_numscalar("c2", sum(p2 :<= 0.05))
end
pnum sec1_14_simulate_estimate estimate1 e1 estimate2 e2 estimate3 e3
pnum sec1_15_simulation_repeated mean mb var vb
pnum sec1_16_simulation_inference count1_true c1 count1_false 10000-c1 count2_true c2 count2_false 10000-c2

parity_close
