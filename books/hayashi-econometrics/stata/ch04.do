* Hayashi, Econometrics, Chapter 4: translog share equations (SUR) and the
* Griliches two-year system (3SLS, multiple-equation GMM) (ch04.do).
clear all
do hy_setup.do
parity_open ch04

import delimited using "$csv/greene.csv", clear asdouble
gen double lpl_pf = ln(price_labor/price_fuel)
gen double lpk_pf = ln(price_capital/price_fuel)
gen double lq = ln(output)
gen double lpl = ln(price_labor)
gen double lpk = ln(price_capital)
gen double lpf = ln(price_fuel)
gen double output_k = output/1e3

psum sec4_7_summ output_k labor_share capital_share fuel_share

sureg (labor_share lpl_pf lpk_pf lq) (capital_share lpl_pf lpk_pf lq)
psys sec4_7_sur
sureg (labor_share lpl_pf lpk_pf lq) (capital_share lpl_pf lpk_pf lq), isure tolerance(1e-12) iterate(1000)
psys sec4_7_isur

constraint 1 [labor_share]lpk_pf = [capital_share]lpl_pf
sureg (labor_share lpl_pf lpk_pf lq) (capital_share lpl_pf lpk_pf lq), constraints(1)
psys sec4_7_sur_r
lincom [labor_share]lpl_pf + 2*[labor_share]lpk_pf + [capital_share]lpk_pf
psc sec4_7_gamma33 r(estimate)
psc sec4_7_gamma33_se r(se)
local g11 = [labor_share]_b[lpl_pf]
local g12 = [labor_share]_b[lpk_pf]
local g22 = [capital_share]_b[lpk_pf]
predict double s1, equation(labor_share)
predict double s2, equation(capital_share)
gen double s3 = 1 - s1 - s2
gen double e12 = (`g12' + s1*s2)/(s1*s2)
gen double e13 = (-`g11' - `g12' + s1*s3)/(s1*s3)
gen double e23 = (-`g12' - `g22' + s2*s3)/(s2*s3)
forvalues k = 1/3 {
    local j = word("12 13 23", `k')
    quietly summarize e`j'
    local eta`j' = r(mean)
}
pnum sec4_7_eta eta12 `eta12' eta13 `eta13' eta23 `eta23'

foreach v in labor_share capital_share fuel_share {
    quietly regress `v' lpl lpk lpf lq
    predict double r_`v', resid
}
quietly correlate r_labor_share r_capital_share r_fuel_share, covariance
matrix C = r(C)*(_N - 1)/(_N - 5)
pnum sec4_7_pooled_cov s11 C[1,1] s12 C[2,1] s13 C[3,1] s22 C[2,2] s23 C[3,2] s33 C[3,3]

* Griliches: the two years as a system
import delimited using "$csv/griliches.csv", clear asdouble
local x1 education iq_score experience tenure southern_residence lives_metro
local x2 education_80 iq_score experience_80 tenure_80 southern_residence_80 lives_metro_80
reg3 (log_wage `x1') (log_wage_80 `x2'), endog(iq_score) exog(mothers_educ kww_score age married)
psys ex4_1_3sls

local z education experience tenure southern_residence lives_metro education_80 experience_80 tenure_80 southern_residence_80 lives_metro_80 mothers_educ kww_score age married
gmm (log_wage - {lw: `x1' _cons}) (log_wage_80 - {lw80: `x2' _cons}), instruments(`z') winitial(unadjusted, independent) twostep
psys ex4_1_gmm
estat overid
psc ex4_1_j r(J)
test [lw]education = [lw80]education_80
psc ex4_1_wald r(chi2)

parity_close
