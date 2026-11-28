* Cunningham, Causal Inference: The Mixtape (2021), Chapter 4 -- Stata reference run.
* The book's code (tea.do, ri.do, ks.do, thornton_ri.do) plus the export lines.
* independence.do is a simulation (Stata's RNG); it is illustrated in Python only.
* Packages: percom (ssc install percom) for -combin-.
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
parity_open ch04

* 4.1 Lady tasting tea (tea.do)
clear
set obs 8
gen cup = _n
gen     guess = 1 in 1
replace guess = 2 in 2
replace guess = 3 in 3
replace guess = 4 in 4
replace guess = 0 in 5/8
tempfile correct
save "`correct'", replace
combin cup, k(4)
gen permutation = _n
destring cup*, replace
cross using `correct'
sort permutation cup
gen     correct = 0
replace correct = 1 if cup_1 == 1 & cup_2 == 2 & cup_3 == 3 & cup_4 == 4
count if correct == 1
local correct `r(N)'
count
local total `r(N)'
* each permutation appears on 8 rows (one per cup)
psc ex4_1_tea_p `correct'/`total'

* 4.2 Exact randomization inference (ri.do)
use "$mixtape/ri.dta", clear
tempfile ri
gen id = _n
save "`ri'", replace
combin id, k(4)
gen permutation = _n
forvalue i = 1/4 {
    ren id_`i' treated`i'
}
destring treated*, replace
cross using `ri'
sort permutation name
replace d = 1 if id == treated1 | id == treated2 | id == treated3 | id == treated4
replace d = 0 if ~(id == treated1 | id == treated2 | id == treated3 | id == treated4)
egen te1 = mean(y) if d == 1, by(permutation)
egen te0 = mean(y) if d == 0, by(permutation)
collapse (mean) te1 te0, by(permutation)
gen ate = te1 - te0
keep ate permutation
psc ex4_2_ate ate[1]
* Unambiguous exact p-values: share of the 70 assignments with a statistic at
* least as large (one-sided) / as large in absolute value (two-sided).
quietly count if ate >= ate[1] - 1e-12
psc ex4_2_ri_p_one r(N)/_N
quietly count if abs(ate) >= abs(ate[1]) - 1e-12
psc ex4_2_ri_p_two r(N)/_N
* The book's rank-based p-value (sensitive to the order of ties)
gsort -ate
gen rank = _n
su rank if permutation == 1
gen pvalue = (`r(mean)'/70)
list pvalue if permutation == 1

* Kolmogorov-Smirnov test (ks.do). The book's do-file draws the two kernel
* densities; ksmirnov is the test they illustrate.
clear
input d y
0 0.22
0 -0.87
0 -2.39
0 -1.79
0 0.37
0 -1.54
0 1.28
0 -0.31
0 -0.74
0 1.72
0 0.38
0 -0.17
0 -0.62
0 -1.10
0 0.30
0 0.15
0 2.30
0 0.19
0 -0.50
0 -0.09
1 -5.13
1 -2.19
1 -2.43
1 -3.83
1 0.50
1 -3.25
1 4.32
1 1.63
1 5.18
1 -0.43
1 7.11
1 4.87
1 -3.10
1 -5.81
1 3.76
1 6.31
1 2.58
1 0.07
1 5.76
1 3.50
end
twoway (kdensity y if d==1) (kdensity y if d==0, lpattern(dash)), title(Kolmogorov-Smirnov test)
ksmirnov y, by(d)
psc ex4_2_ks_d r(D)
psc ex4_2_ks_p r(p)

* 4.3 Thornton (2008) HIV results (thornton_ri.do): the observed SDO. The 1000
* random permutations use Stata's RNG and cannot be reproduced in Python.
use "$mixtape/thornton_hiv.dta", clear
egen te1 = mean(got) if any == 1
egen te0 = mean(got) if any == 0
collapse (mean) te1 te0
gen ate = te1 - te0
psc ex4_3_sdo ate[1]

parity_close
