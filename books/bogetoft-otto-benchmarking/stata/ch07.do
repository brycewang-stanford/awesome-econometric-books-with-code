* Bogetoft and Otto, Benchmarking with DEA, SFA, and R: Chapters 7-8,
* stochastic frontier analysis (ch07.do). Reference run for ch07_sfa.py.
clear all
do bo_setup.do
parity_open ch07
global tight technique(nr) tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-10) iterate(200)

* 7.1 sfa.Rd: normal-half-normal frontier, linear in x1, x2 (simulated data)
import delimited using "$csv/sfa_sim.csv", clear asdouble
frontier y x1 x2, distribution(hnormal) $tight
pfront ex7_1
predict double te, te
predict double u, u
predict double m, m
gen double teJ = exp(-u)
gen double teM = exp(-m)
pvec ex7_1_te te te
pvec ex7_1_teJ teJ te
pvec ex7_1_teMode teM te

* 7.2 milkProd: log Cobb-Douglas frontier of milk on energy, vet, cows
import delimited using "$csv/milkProd.csv", clear asdouble
foreach v in milk energy vet cows {
    gen double l`v' = ln(`v')
}
frontier lmilk lenergy lvet lcows, distribution(hnormal) $tight
pfront ex7_2_milk
predict double te, te
pvec ex7_2_milk_te te te

* 7.3 pigdata: log Cobb-Douglas cost frontier, prices relative to w6 (not in the help pages)
import delimited using "$csv/pigdata.csv", clear asdouble
gen double lc = ln(cost/w6)
gen double ly2 = ln(y2)
gen double ly4 = ln(y4)
forvalues j = 1/5 {
    gen double lw`j' = ln(w`j'/w6)
}
frontier lc ly2 ly4 lw1 lw2 lw3 lw4 lw5, cost distribution(hnormal) $tight
pfront ex7_3_pigcost
* After a cost frontier, Stata's -predict, te- is E[exp(u) | e] (>= 1), the
* cost-inefficiency ratio. StatsPAI's efficiency("bc") is E[exp(-u) | e]
* (<= 1), the Battese-Coelli formula with u entering the cost function as +u:
* computed here from Stata's own estimates.
predict double xb, xb
gen double e = lc - xb
scalar su2 = e(sigma_u)^2
scalar sv2 = e(sigma_v)^2
scalar ss = sqrt(su2*sv2/(su2+sv2))
gen double mus = e*su2/(su2+sv2)
gen double te = exp(-mus + ss^2/2)*normal(mus/ss - ss)/normal(mus/ss)
pvec ex7_3_pigcost_te te te
* Stata's own predict, te after a cost frontier: E[exp(u) | e] >= 1
predict double tes, te
pvec ex7_3_pigcost_testata tes te

parity_close
