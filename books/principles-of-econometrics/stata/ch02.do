* Hill, Griffiths and Lim, Principles of Econometrics (5th ed.), Chapter 2:
* the simple linear regression model -- Stata reference run of chap02.do
* from Adkins and Hill, Using Stata for Principles of Econometrics (5th ed.).
clear all
do poe_setup.do
parity_open ch02

* Example 2.3  The food expenditure data
use "$poe/food", clear
psum ex2_3 food_exp income

* Example 2.4a  Estimating the food expenditure relation
regress food_exp income
pex ex2_4a

* Example 2.4b  Prediction and elasticity
lincom _b[_cons] + _b[income]*20
plc ex2_4b_pred20
margins, at(income=(10 20 30))
pmg ex2_4b_margins
margins, eyex(income) atmeans
pmg ex2_4b_elas_mean
margins, eyex(income)
pmg ex2_4b_elas_avg
predict yhat, xb
generate elas = _b[income]*income/yhat
summarize elas
psc ex2_4b_elas_avg_sum r(mean)

* Example 2.5  The variances and covariance of b1 and b2
psc ex2_5_var_b1 _se[_cons]^2
psc ex2_5_var_b2 _se[income]^2
matrix V = e(V)
psc ex2_5_cov V[1,2]

* Example 2.6  A quadratic house price model
use "$poe/br", clear
psum ex2_6_data price sqft
regress price c.sqft#c.sqft
pex ex2_6
margins, dydx(*) at(sqft=(2000 4000 6000))
pmg ex2_6_slope
margins, eyex(*) at(sqft=(2000 4000 6000))
pmg ex2_6_elas
margins, eyex(*)
pmg ex2_6_elas_avg
predict price2
generate elas2 = 2*_b[c.sqft#c.sqft]*(sqft^2)/price2
summarize elas2
psc ex2_6_elas2_sum r(mean)

* Example 2.7  A log-linear house price model
generate lprice = ln(price)
reg lprice sqft
pex ex2_7
margins, at(sqft=(2000 4000)) expression(exp(xb()))
pmg ex2_7_pred
margins, at(sqft=(2000 4000)) expression(exp(xb())) dydx(sqft)
pmg ex2_7_slope
margins, at(sqft=(2000 4000)) expression(exp(xb())) eyex(sqft)
pmg ex2_7_elas
generate me = _b[sqft]*exp(_b[_cons] + _b[sqft]*sqft)
summarize me
psc ex2_7_me_sum r(mean)
margins, expression(exp(xb())) dydx(sqft)
pmg ex2_7_me_avg
margins, expression(exp(xb())) eyex(sqft)
pmg ex2_7_elas_avg

* Example 2.8/2.9  An indicator variable: University Town
use "$poe/utown", clear
regress price utown
pex ex2_9
ttest price, by(utown)
psc ex2_9_ttest r(t)

* Appendix 2A  Average marginal effects and elasticities by nlcom
use "$poe/food", clear
summarize income
scalar xbar = r(mean)
quietly regress food_exp income
nlcom _b[income]*xbar/(_b[_cons]+_b[income]*xbar)
pnl ex2a_1
use "$poe/br", clear
quietly regress price c.sqft#c.sqft
nlcom 2*_b[c.sqft#c.sqft]*(2000^2)/(_b[_cons]+_b[c.sqft#c.sqft]*(2000^2))
pnl ex2a_2
gen lprice = log(price)
quietly regress lprice sqft
nlcom _b[sqft]*exp(_b[_cons]+_b[sqft]*2000)
pnl ex2a_3

* Appendix 2B  Monte Carlo experiments (POE5 Appendix 2H): x fixed at 10 or
* 20, and x = 15 + 1.6 z; y = 100 + 10 x + 50 u. The draws z, u come from
* poe_data.py; replication 1 is the single sample of the text.
local k = 0
foreach design in fixed_x random_x {
    local ++k
    import delimited using "$poe/mc_ch02_`design'.csv", clear asdouble
    if "`design'" == "fixed_x" gen double x = cond(i > 20, 20, 10)
    else gen double x = 15 + 1.6*z
    gen double y = 100 + 10*x + 50*u
    regress y x if rep == 1
    pex ex2b_`k'_`design'_sample
    statsby b1r=_b[_cons] b2r=_b[x] sig2r=(e(rmse)^2) b2ser=_se[x], by(rep) clear nodots: regress y x
    foreach v in b1r b2r sig2r b2ser {
        summarize `v'
        file write pfile "ex2b_`k'_`design'_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
    }
}
parity_close
