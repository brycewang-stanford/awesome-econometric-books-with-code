* Cameron, Analysis of Economics Data (2022)
* Chapter 12 -- further topics in multiple regression (aed_ch12.do).
clear all
do aed_setup.do
parity_open ch12

* --- 12.1 robust standard errors
use "$dd/AED_HOUSE.DTA", clear
regress price size bedrooms bathrooms lotsize age monthsold, vce(robust)
pex sec12_1_robust

* --- 12.1 GDP growth: mean, autocorrelation, Newey-West (tsset by quarter)
use "$dd/AED_REALGDPPC.DTA", clear
mean growth
pmean sec12_1_mean
regress growth
pex sec12_1_growth
generate double growthlag1 = growth[_n-1]
correlate growth growthlag1
pnum sec12_1_lag1 corr r(rho)
forvalues k = 1/5 {
    quietly correlate growth l`k'.growth
    pnum sec12_1_pwcorr l`k' r(rho)
}
pcorrgram sec12_1_corrgram growth 10
newey growth, lag(0)
pex sec12_1_newey0
newey growth, lag(5)
pex sec12_1_newey5

* --- 12.2 prediction, bivariate
use "$dd/AED_HOUSE.DTA", clear
regress price size
lincom _cons + size*2000
plc sec12_2_cm
local s_cm = r(se)
local y_cm = r(estimate)
quietly summarize size
scalar xbar = r(mean)
scalar n = r(N)
scalar sxx = (r(N)-1)*r(Var)
quietly regress price size
scalar s_f = e(rmse)*sqrt(1+1/n+(2000-xbar)^2/sxx)
scalar tcrit = invttail(n-2,.025)
pnum sec12_2_forecast s_cm `s_cm' s_f s_f lb `y_cm'-tcrit*s_f ub `y_cm'+tcrit*s_f

* --- 12.2 prediction, multiple regression
quietly regress price size bedrooms bathrooms lotsize age monthsold
scalar s_e = e(rmse)
scalar tcrit = invttail(e(df_r),.025)
lincom _cons + size*2000 + bedrooms*4 + bathrooms*2 + lotsize*2 + age*40 + monthsold*6
plc sec12_2_cm_mult
scalar s_f = sqrt(s_e^2 + r(se)^2)
pnum sec12_2_forecast_mult s_f s_f lb r(estimate)-tcrit*s_f ub r(estimate)+tcrit*s_f
quietly regress price size bedrooms bathrooms lotsize age monthsold, vce(robust)
lincom _cons + size*2000 + bedrooms*4 + bathrooms*2 + lotsize*2 + age*40 + monthsold*6
plc sec12_2_cm_mult_rob
pnum sec12_2_forecast_mult_rob s_f sqrt(s_e^2+r(se)^2)

* --- 12.8 Bayesian regression (default priors normal(0,10000), igamma(.01,.01))
generate double pricenew = price/1000
bayes, rseed(10101): regress pricenew size
pmcmc sec12_8_bayes_k
bayes, rseed(10101): regress price size
pmcmc sec12_8_bayes

parity_close
