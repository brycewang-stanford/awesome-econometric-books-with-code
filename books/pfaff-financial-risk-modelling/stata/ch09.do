* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 9 (ch09.do).
clear all
do pf_setup.do
parity_open ch09

* Listing 9.1: losses of DAX, SMI, CAC, FTSE, t-GARCH(1,1)
import delimited using "$csv/EuStockMarkets.csv", clear asdouble case(preserve)
foreach v in DAX SMI CAC FTSE {
    gen double l`v' = -100 * (ln(`v') - ln(`v'[_n-1]))
}
drop in 1
gen t = _n
tsset t
local T = _N
local fc
local rs
foreach v in DAX SMI CAC FTSE {
    tsfine arch l`v', arch(1) garch(1) distribution(t) $tight
    display "ll = " %20.10f e(ll)
    local lv = lower("`v'")
    parch ex9_1_garch_`lv'
    predict double h`v', variance
    predict double e`v', residuals
    gen double z`v' = e`v' / sqrt(h`v')
    scalar sig_`v' = sqrt(_b[ARCH:_cons] + _b[ARCH:L.arch] * e`v'[`T']^2 + _b[ARCH:L.garch] * h`v'[`T'])
    scalar nu_`v' = exp(_b[lndfm2:_cons]) + 2
    quietly summarize z`v'
    scalar m_`v' = r(mean)
    scalar s_`v' = r(sd)
    local fc `fc' sigma_`v' sig_`v' nu_`v' nu_`v'
    local rs `rs' mean_`v' m_`v' sd_`v' s_`v' z1_`v' z`v'[1] z2_`v' z`v'[2] z3_`v' z`v'[3]
}
pnum ex9_1_fcst `fc'
pnum ex9_1_resid `rs'

* Listing 9.2: GM and UTX discrete returns, Kendall's tau and the implied copula parameters
import delimited using "$csv/DJ_df.csv", clear asdouble case(preserve)
gen double rGM = 100 * (GM / GM[_n-1] - 1)
gen double rUTX = 100 * (UTX / UTX[_n-1] - 1)
drop in 1
ktau rGM rUTX
scalar tau = r(tau_b)
pnum ex9_2_tau N r(N) tau_b tau
pnum ex9_2_itau clayton 2*tau/(1-tau) gumbel 1/(1-tau)

parity_close
