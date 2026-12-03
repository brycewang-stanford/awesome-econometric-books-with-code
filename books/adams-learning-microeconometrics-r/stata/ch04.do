* Adams, Learning Microeconometrics with R -- Chapter 4, demand (ch04.do).
* The simulated draws are the ones ch04_demand.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch04

* 4.2 revealed preference
import delimited "$adm/sim/ch04_u.csv", asdouble clear
tempfile u
save `u'
import delimited "$adm/sim/ch04_p.csv", asdouble clear
mkmat p, matrix(P)
use `u', clear
gen double buy = u - 2 > 0
quietly summarize buy
scalar est = r(mean)
local cmd pnum sec4_2_share est est true 1-normal((2-1)/3)
forvalues i = 1/9 {
    quietly count if u - P[`i', 1] > 0
    scalar s`i' = r(N)/_N
    local cmd `cmd' s`i' s`i'
}
`cmd'

* 4.3 discrete choice
import delimited "$adm/sim/ch04_dc.csv", asdouble clear
gen double ystar = 2 - 3*x + u
gen double y = ystar > 0
regress y x
pex sec4_3_lm1

* 4.4 maximum likelihood
preserve
import delimited "$adm/sim/ch04_coin.csv", asdouble clear
gen double head = r < 0.367
quietly summarize head
pnum sec4_4_binomial p_hat r(mean) c53 comb(5,3) p34 comb(100,34)*0.5^100
restore
regress ystar x
pnum sec4_4_ml_ols sig_ml sqrt(e(rss)/e(N)) a _b[_cons] b _b[x]
probit y x
pex sec4_4_probit

* 4.5 McFadden: probit and logit
import delimited "$adm/sim/ch04_mcf.csv", asdouble clear
gen double d2 = xa2 - xb2
gen double d3 = xa3 - xb3
gen double v = -2*d2 + 3*d3
gen double y1 = v + ua > 0
gen double y2 = v + wa - wb > 0
probit y1 d2 d3
pex sec4_5_glm1
logit y2 d2 d3
pex sec4_5_glm2

* 4.6 multinomial choice: conditional logit, outside good = all zeros
import delimited "$adm/sim/ch04_mnl.csv", asdouble clear
gen long id = _n - 1
gen double U1 = -1 - 3*x11 + 4*x21 + u1
gen double U2 = -1 - 3*x12 + 4*x22 + u2
gen byte ch = cond(U1 > 0 & U1 > U2, 1, cond(U2 > 0 & U2 > U1, 2, 0))
expand 3
bysort id: gen byte alt = _n - 1
gen double chosen = alt == ch
gen double cons = alt > 0
gen double x1 = cond(alt == 1, x11, cond(alt == 2, x12, 0))
gen double x2 = cond(alt == 1, x21, cond(alt == 2, x22, 0))
clogit chosen cons x1 x2, group(id)
pex sec4_6_mlogit

* 4.7 demand for rail (NHTS 2017)
import delimited "$adm/hhpub.csv", asdouble clear
gen str5 choice = ""
replace choice = "car" if car == 1
replace choice = "bus" if bus == 1
replace choice = "train" if train == 1
gen double car1 = choice == "car" if choice != ""
gen double train1 = choice == "train" if choice != ""
gen double home = cond(homeown == 1, 1, cond(homeown > 1, 0, .))
gen double income = hhfaminc if hhfaminc > 0
gen double density = htppopdn/1000 if htppopdn != -9
gen double urban1 = urban == 1
keep if wrkcount > 0 & inlist(msacat, 1, 2)
rename rail rail_code
gen double rail = rail_code == 1
local vars car1 train1 home hhsize income urban1 density
foreach v of local vars {
    drop if missing(`v')
}
drop if missing(msacat)

local r pnum sec4_7_summary_rail
local nr pnum sec4_7_summary_norail
foreach v of local vars {
    local n = cond("`v'" == "hhsize", "HHSIZE", "`v'")
    quietly summarize `v' if rail == 1
    scalar r_`v' = r(mean)
    quietly summarize `v' if rail == 0
    scalar n_`v' = r(mean)
    local r `r' `n' r_`v'
    local nr `nr' `n' n_`v'
}
quietly count if rail == 1
scalar r_n = r(N)
quietly count if rail == 0
scalar n_n = r(N)
`r' n r_n
`nr' n n_n

logit car1 home hhsize income urban1 density if rail == 0
pex sec4_7_glm_nr
logit car1 home hhsize income urban1 density if rail == 1
pex sec4_7_glm_r

preserve
keep if rail == 1
gen long id = _n
gen byte ch = cond(choice == "car", 1, cond(choice == "train", 2, 0))
expand 3
bysort id: gen byte alt = _n - 1
gen double chosen = alt == ch
gen double cons = alt > 0
foreach v in home hhsize income urban1 {
    gen double a_`v' = cond(alt == 1, `v', 0)
}
gen double a_density = cond(alt == 2, density, 0)
clogit chosen cons a_home a_hhsize a_income a_urban1 a_density, group(id)
pex sec4_7_mlogit
restore
keep if rail == 0
gen double v_car = _b[cons] + _b[a_home]*home + _b[a_hhsize]*hhsize + _b[a_income]*income + _b[a_urban1]*urban1
gen double v_train = _b[cons] + _b[a_density]*density
gen double p_train = exp(v_train)/(1 + exp(v_car) + exp(v_train))
quietly summarize p_train
pnum sec4_7_predict p_train r(mean)

parity_close
