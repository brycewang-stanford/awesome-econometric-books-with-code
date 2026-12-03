* Imai, Quantitative Social Science, Chapter 6 -- probability (ch06.do).
* Simulations read the draws written by ch06_probability.py (<cache>/sim/).
clear all
set maxvar 5000
do qss_setup.do
parity_open ch06

* 6.1.2 birthday problem, k = 2..50
forvalues k = 2/50 {
    pnum sec6_1_birthday k`=`k'-1' 1-exp(lnfactorial(365)-(`k'*ln(365)+lnfactorial(365-`k')))
}
* 6.1.4 simulated groups of 23
import delimited using "$qss/sim/ch06_birthday.csv", varnames(nonames) clear
putmata B = (v*), replace
* (a group has a shared birthday when it has fewer than 23 distinct days)
mata: dup = J(rows(B), 1, 0)
mata: for (i = 1; i <= rows(B); i++) dup[i] = rows(uniqrows(B[i, .]')) < 23
mata: st_numscalar("ev", sum(dup))
pnum sec6_1_birthday_sim answer ev/1000
pnum sec6_1_choose choose comb(84,6)

* 6.2.1-6.2.2 Florida voters
qssimport PROBABILITY FLVoters.csv
local before = _N
egen nmiss = rowmiss(_all)
drop if nmiss
drop nmiss
pnum sec6_2_dim before `before' after _N
ptab sec6_2_margin_race race
ptab sec6_2_margin_gender gender
ptab sec6_2_race_female race if gender == "f"
ptab sec6_2_joint race gender
gen double age_group = cond(age <= 20, 1, cond(age <= 40, 2, cond(age <= 60, 3, 4)))
gen cell = race + "|" + string(age_group) + "|" + gender
ptab sec6_2_joint3 cell
ptab sec6_2_margin_age age_group
ptab sec6_2_joint2 age_group gender
count if race == "black" & age_group == 4 & gender == "f"
local b4f = r(N)/_N
count if age_group == 4
local p4 = r(N)/_N
count if age_group == 4 & gender == "f"
local p4f = r(N)/_N
pnum sec6_2_cond given_age `b4f'/`p4' given_age_female `b4f'/`p4f' p_4f `p4f'
tempfile fl
save `fl'

* 6.2.3 Monty Hall: the car is behind door 3
preserve
import delimited using "$qss/sim/ch06_monty.csv", varnames(1) clear
gen noswitch = first == 3
* if the first door hides the car Monty opens one goat and the other goat
* remains; otherwise he opens the only goat left and the car remains
gen switch = first != 3
summarize noswitch
local ns = r(mean)
summarize switch
pnum sec6_2_monty noswitch `ns' switch r(mean)
restore

* 6.2.4 race from surname and residence
qssimport PROBABILITY names.csv
summarize count
local total = r(sum)
tempfile names
save `names'
use `fl', clear
merge m:1 surname using `names', keep(match) nogenerate
pnum sec6_2_surname_n n _N
egen double top = rowmax(pctwhite pctblack pctapi pcthispanic pctothers)
local terms
foreach r in white:pctwhite black:pctblack hispanic:pcthispanic asian:pctapi {
    gettoken race v : r, parse(":")
    local v = substr("`v'", 2, .)
    gen byte hit = top == `v'
    summarize hit if race == "`race'"
    local acc_`race' = r(mean)
    gen byte right = race == "`race'"
    summarize right if hit
    local fdr_`race' = 1 - r(mean)
    drop hit right
}
pnum sec6_2_surname_acc white `acc_white' black `acc_black' hispanic `acc_hispanic' asian `acc_asian'
pnum sec6_2_surname_fdr white `fdr_white' black `fdr_black' hispanic `fdr_hispanic' asian `fdr_asian'
drop top
tempfile flnames
save `flnames'

qssimport PROBABILITY FLCensusVTD.csv
foreach g in white black api hispanic others {
    summarize `g' [aw = totalpop]
    local rp_`g' = r(mean)
}
pnum sec6_2_race_prop white `rp_white' black `rp_black' api `rp_api' hispanic `rp_hispanic' others `rp_others'
tempfile census
save `census'
use `flnames', clear
gen double name_white = pctwhite/100*(count/`total')/`rp_white'
gen double name_black = pctblack/100*(count/`total')/`rp_black'
gen double name_api = pctapi/100*(count/`total')/`rp_api'
gen double name_hispanic = pcthispanic/100*(count/`total')/`rp_hispanic'
gen double name_others = pctothers/100*(count/`total')/`rp_others'
merge m:1 county vtd using `census', keep(match) nogenerate
gen double residence = name_white*white + name_black*black + name_hispanic*hispanic ///
    + name_api*api + name_others*others
foreach g in white black hispanic api {
    gen double pre_`g' = name_`g'*`g'/residence
}
gen double pre_others = 1 - pre_white - pre_black - pre_hispanic - pre_api
egen double top = rowmax(pre_white pre_black pre_hispanic pre_api pre_others)
pnum sec6_2_bayes_n n _N
foreach r in white:white black:black hispanic:hispanic asian:api {
    gettoken race v : r, parse(":")
    local v = substr("`v'", 2, .)
    gen byte hit = top == pre_`v'
    summarize hit if race == "`race'"
    local acc_`race' = r(mean)
    gen byte right = race == "`race'"
    summarize right if hit
    local fdr_`race' = 1 - r(mean)
    drop hit right
}
pnum sec6_2_bayes_acc white `acc_white' black `acc_black' hispanic `acc_hispanic' asian `acc_asian'
pnum sec6_2_bayes_fdr white `fdr_white' black `fdr_black' hispanic `fdr_hispanic' asian `fdr_asian'
psumr sec6_2_white_preblack pre_black if surname == "WHITE"
use `names', clear
summarize pctblack if surname == "WHITE"
pnum sec6_2_white_pctblack pctblack r(mean)

* 6.3.1-6.3.5 distributions; Bernoulli draws from shared uniforms
pnum sec6_3_dist dunif 1 punif (1-(-2))/4 dbinom binomialp(3,2,0.5) pbinom binomial(3,1,0.5) ///
    tie1000 binomialp(1000,500,0.5) tie10000 binomialp(10000,5000,0.5) ///
    tie100000 binomialp(100000,50000,0.5) within1 normal(1)-normal(-1) within2 normal(2)-normal(-2) ///
    within1_ms normal((7-5)/2)-normal((3-5)/2) within2_ms normal((9-5)/2)-normal((1-5)/2)
import delimited using "$qss/sim/ch06_bernoulli.csv", varnames(nonames) asdouble clear
gen double y = v1 <= 0.5
summarize y
pnum sec6_3_bernoulli mean r(mean) var r(Var) theory 0.5*0.5

* 6.3.6-6.3.7 simulated electoral college
qssimport PROBABILITY pres08.csv
gen double p = obama/(obama + mccain)
gen double pb = binomialtail(1000, 501, p)
gen double m = ev*pb
gen double v = pb*(1 - pb)*ev^2
putmata EV = ev, replace
summarize m
local mean = r(sum)
summarize v
pnum sec6_3_ev_theory mean `mean' var r(sum) sd sqrt(r(sum))
import delimited using "$qss/sim/ch06_ev.csv", varnames(nonames) clear
putmata D = (v*), replace
clear
set obs 10000
mata: st_store(., st_addvar("double", "ev"), (D :> 500)*EV)
psumr sec6_3_ev_sim ev
summarize ev
pnum sec6_3_ev_var var r(Var)

* 6.4.1 law of large numbers: running means at every tenth sample size
import delimited using "$qss/sim/ch06_lln.csv", varnames(1) asdouble clear
gen double mb = sum(xb)/_n
gen double mu = sum(xu)/_n
forvalues j = 1/100 {
    pnum sec6_4_lln_binom n`j' mb[`=10*`j'']
}
forvalues j = 1/100 {
    pnum sec6_4_lln_unif n`j' mu[`=10*`j'']
}

* 6.4.2 central limit theorem
import delimited using "$qss/sim/ch06_clt_binom.csv", varnames(nonames) asdouble clear
putmata CB = (v*), replace
import delimited using "$qss/sim/ch06_clt_unif.csv", varnames(nonames) asdouble clear
putmata CU = (v*), replace
clear
set obs 1000
mata: st_store(., st_addvar("double", "zb"), (rowsum(CB)/1000 :- 2)/sqrt(1.6/1000))
mata: st_store(., st_addvar("double", "zu"), (rowsum(CU)/1000 :- 0.5)/sqrt(1/(12*1000)))
forvalues j = 1/1000 {
    pnum sec6_4_clt_binom s`j' zb[`j']
}
forvalues j = 1/1000 {
    pnum sec6_4_clt_unif s`j' zu[`j']
}
gen double ob = abs(zb) > 1.96
gen double ou = abs(zu) > 1.96
summarize zb
local mb = r(mean)
local sb = r(sd)
summarize ob
local ob = r(mean)
summarize zu
local mu = r(mean)
local su = r(sd)
summarize ou
pnum sec6_4_clt mean_b `mb' sd_b `sb' out_b `ob' mean_u `mu' sd_u `su' out_u r(mean)

parity_close
