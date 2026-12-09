* Train, Discrete Choice Methods with Simulation, Chapter 5 (ch05.do):
* Exercise 4, multinomial probit on the Mode data.
* cmmprobit simulates the choice probabilities (Hammersley points), so its
* estimates carry simulation error; sp.mprobit integrates them numerically.
* With the unrestricted covariance the simulated likelihood is too flat for
* Stata's convergence criteria: from the default start (and from StatsPAI's
* estimates as well) the iterations reach log likelihood -348.146 and then
* only "back up". The run stops after 40 iterations and its estimates are
* the reference (convergence not achieved).
clear all
do dcm_setup.do
parity_open ch05

import delimited using "$csv/Mode.csv", clear asdouble
gen id = _n
reshape long cost_ time_, i(id) j(alt) string
rename (cost_ time_) (cost time)
gen chosen = choice == alt
sort id alt
cmset id alt

cmmprobit chosen cost time, basealternative(bus) intpoints(2000) difficult iterate(40)
pterms ex5_1 cost cost time time car:_cons car:_cons carpool:_cons carpool:_cons rail:_cons rail:_cons lnl2_2 /lnl2_2 lnl3_3 /lnl3_3 l2_1 /l2_1 l3_1 /l3_1 l3_2 /l3_2
psc ex5_1_ll e(ll)
estat covariance
matrix C = r(cov)
matrix list C
local nm car carpool rail
forvalues i = 1/3 {
    forvalues j = 1/`i' {
        local r : word `i' of `nm'
        local c : word `j' of `nm'
        file write pfile "ex5_1_cov,v_`r'_`c'," %21.0g (C[`i',`j']) ",0" _n
    }
}
predict double p
pshare ex5_3_share p alt
* Exercise 4(d): the shares when the car's cost doubles, estimates held
replace cost = 2 * cost if alt == "car"
predict double p2
pshare ex5_4_share p2 alt

parity_close
