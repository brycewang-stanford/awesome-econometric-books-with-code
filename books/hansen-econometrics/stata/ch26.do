* Hansen, Econometrics, Chapter 26: multiple choice -- Stata reference run of
* chapter26.do (Koppelman travel-mode data). Marginal effects after cmmprobit
* and the mixed logit (simulated) are not exported.
clear all
do hansen_setup.do
parity_open ch26

use "$h/Koppelman", clear
cmset case alternative
cmclogit choice cost intime, basealternative(train) casevars(income urban)
pnz sec26_9_cmclogit
psc sec26_9_cmclogit_ll e(ll)
foreach v in cost intime {
    foreach a in train air car {
        quietly margins, dydx(`v') outcome(train) alternative(`a')
        file write pfile "sec26_9_cmclogit_margins,`v'_`a'," %21.0g (r(b)[1,1]) "," %21.0g (sqrt(r(V)[1,1])) _n
    }
}

gen air_income = income*(alternative == 2)
gen bus_income = income*(alternative == 3)
gen car_income = income*(alternative == 4)
gen air_urban = urban*(alternative == 2)
gen bus_urban = urban*(alternative == 3)
gen car_urban = urban*(alternative == 4)
nlogitgen type = alternative(CarAir: car | air, TrainBus: train | bus)
constraint 1 [/type]TrainBus_tau = 1
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
nlogit choice cost intime air_income air_urban bus_income bus_urban car_income car_urban || type: || alternative:, ///
    case(case) base(train) constraints(1) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
matrix b = e(b)
matrix V = e(V)
forvalues j = 1/`=colsof(b) - 1' {
    local nm : word `j' of `: colnames b'
    local eq : word `j' of `: coleq b'
    file write pfile "sec26_9_nlogit,`eq'_`nm'," %21.0g (b[1,`j']) "," %21.0g (sqrt(V[`j',`j'])) _n
}
psc sec26_9_nlogit_ll e(ll)

cmset case alternative
cmmprobit choice cost intime, basealternative(train) casevars(income urban) ///
    correlation(independent) stddev(homoskedastic) intpoints(3000)
pnz sec26_9_probit_ind
psc sec26_9_probit_ind_ll e(ll)

cmmprobit choice cost intime, basealternative(train) scalealternative(air) casevars(income urban) intpoints(3000)
matrix b = e(b)
matrix V = e(V)
forvalues j = 1/11 {
    local nm : word `j' of `: colnames b'
    local eq : word `j' of `: coleq b'
    file write pfile "sec26_9_probit_unr,`eq'_`nm'," %21.0g (b[1,`j']) "," %21.0g (sqrt(V[`j',`j'])) _n
}
psc sec26_9_probit_unr_ll e(ll)

parity_close
