* Train, Discrete Choice Methods with Simulation, Chapter 5 (ch05.do):
* Exercise 4, multinomial probit on the Mode data.
* cmmprobit simulates the choice probabilities (Hammersley points). With the
* unrestricted covariance its simulated likelihood is too flat for Stata's
* convergence criteria: from the default start the iterations reach log
* likelihood -348.146 and then only "back up", with a singular Hessian. It is
* therefore not the reference. The do-file maximises the same likelihood with
* the trivariate normal probabilities integrated numerically (Mata's
* mvnormalqp() and optimize()), starting from the point where cmmprobit stops.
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
matrix list e(b)
estat covariance
matrix b0 = (_b[cost], _b[time], _b[car:_cons], _b[carpool:_cons], _b[rail:_cons], ///
    _b[/lnl2_2], _b[/lnl3_3], _b[/l2_1], _b[/l3_1], _b[/l3_2])

* one row per commuter; alternatives in the order bus (base), car, carpool, rail
keep id alt cost time chosen
reshape wide cost time chosen, i(id) j(alt) string
gen byte ch = 1*chosenbus + 2*chosencar + 3*chosencarpool + 4*chosenrail

mata:
// covariance of the error differences with bus: var(car) = 2, as in cmmprobit
real matrix dcov(real rowvector b)
{
    real matrix L
    L = (sqrt(2), 0, 0 \ b[8], exp(b[6]), 0 \ b[9], b[10], exp(b[7]))
    return(L*L')
}
// N x 4 utilities, then the probability of alternative j for every row of U
real matrix util(real rowvector b, real matrix C, real matrix T)
{
    return(b[1]*C + b[2]*T + J(rows(C), 1, (0, b[3..5])))
}
real colvector prob(real scalar j, real matrix U, real rowvector b)
{
    real matrix M, V, D
    real colvector sd
    real rowvector k
    k = select((1, 2, 3, 4), (1, 2, 3, 4) :!= j)
    M = I(4)[k, .]; M[., j] = J(3, 1, -1)            // e_k - e_j
    M = M[., (2, 3, 4)]                              // e_bus = 0
    V = M*dcov(b)*M'; sd = sqrt(diagonal(V))
    D = (U[., j] :- U[., k]) :/ sd'
    return(mvnormalqp(D, vech(V :/ (sd*sd'))', 60))
}
void mnpll(real scalar todo, real rowvector b, real matrix C, real matrix T, real colvector ch,
           real scalar lnf, real rowvector g, real matrix H)
{
    real matrix U
    real scalar j
    U = util(b, C, T); lnf = 0
    for (j = 1; j <= 4; j++) lnf = lnf + sum(ln(prob(j, select(U, ch :== j), b)))
}
C = st_data(., ("costbus", "costcar", "costcarpool", "costrail"))
T = st_data(., ("timebus", "timecar", "timecarpool", "timerail"))
ch = st_data(., "ch")
S = optimize_init()
optimize_init_evaluator(S, &mnpll())
optimize_init_evaluatortype(S, "d0")
optimize_init_argument(S, 1, C)
optimize_init_argument(S, 2, T)
optimize_init_argument(S, 3, ch)
optimize_init_params(S, st_matrix("b0"))
optimize_init_singularHmethod(S, "hybrid")
optimize_init_conv_ptol(S, 1e-10)
optimize_init_conv_vtol(S, 1e-12)
optimize_init_conv_nrtol(S, 1e-8)
b = optimize(S)
printf("converged %g, log likelihood %12.6f\n", optimize_result_converged(S), optimize_result_value(S))
st_matrix("bx", b)
st_matrix("sx", sqrt(diagonal(optimize_result_V_oim(S)))')
st_numscalar("llx", optimize_result_value(S))
st_matrix("Cx", dcov(b))
// mean predicted probabilities, then with the car's cost doubled (Exercise 4(d))
P = J(1, 4, .); P2 = P
for (j = 1; j <= 4; j++) P[j] = mean(prob(j, util(b, C, T), b))
C[., 2] = 2*C[., 2]
for (j = 1; j <= 4; j++) P2[j] = mean(prob(j, util(b, C, T), b))
st_matrix("P1", P); st_matrix("P2", P2)
end

local k = 0
foreach t in cost time car:_cons carpool:_cons rail:_cons lnl2_2 lnl3_3 l2_1 l3_1 l3_2 {
    local ++k
    file write pfile "ex5_1,`t'," %21.0g (bx[1,`k']) "," %21.0g (sx[1,`k']) _n
}
file write pfile "ex5_1,_N," %21.0g (4*_N) "," _n
psc ex5_1_ll llx
local nm car carpool rail
forvalues i = 1/3 {
    forvalues j = 1/`i' {
        local r : word `i' of `nm'
        local c : word `j' of `nm'
        file write pfile "ex5_1_cov,v_`r'_`c'," %21.0g (Cx[`i',`j']) ",0" _n
    }
}
local k = 0
foreach a in bus car carpool rail {
    local ++k
    file write pfile "ex5_3_share,`a'," %21.0g (P1[1,`k']) ",0" _n
    file write pfile "ex5_4_share,`a'," %21.0g (P2[1,`k']) ",0" _n
}

parity_close
