* Principles of Econometrics (5th ed.), Chapter 6: further inference in the
* multiple regression model -- Stata reference run of chap06.do (Adkins and
* Hill), with its modelsel and rmse programs written out.
clear all
do poe_setup.do
parity_open ch06
use "$poe/andy", clear

* Example 6.1  F test of advertising (restricted vs unrestricted SSE)
regress sales price advert c.advert#c.advert
pex ex6_1_u
scalar sseu = e(rss)
scalar dfu = e(df_r)
regress sales price
pex ex6_1_r
scalar fstat = ((e(rss) - sseu)/2)/(sseu/dfu)
psc ex6_1_f fstat
psc ex6_1_p Ftail(2, dfu, fstat)

* Example 6.2  The same test with test
regress sales price advert c.advert#c.advert
test (advert)(c.advert#c.advert)
psc ex6_2_f r(F)
* Example 6.3  Overall significance
psc ex6_3_f e(F)
* Example 6.4  F = t^2 for a single coefficient
test price
psc ex6_4_f r(F)
* Examples 6.5-6.6  Is advertising of 1.9 optimal?
test _b[advert] + 3.8*_b[c.advert#c.advert] = 1
psc ex6_5_f r(F)
lincom _b[advert] + 3.8*_b[c.advert#c.advert] - 1
plc ex6_5
psc ex6_6_p ttail(e(df_r), r(estimate)/r(se))
* Example 6.7  Two joint restrictions
test (_b[advert]+3.8*_b[c.advert#c.advert]=1) (_b[_cons] + 6*_b[price] + 1.9*_b[advert] + 3.61*_b[c.advert#c.advert] = 80)
psc ex6_7_f r(F)
* Example 6.8  A nonlinear hypothesis
testnl (1-_b[advert])/(2*_b[c.advert#c.advert]) = 1.9
psc ex6_8_f cond(missing(r(F)), r(chi2), r(F))
nlcom (1-_b[advert])/(2*_b[c.advert#c.advert]) - 1.9
pnl ex6_8

* Example 6.9  Restricted least squares: beer demand without money illusion
use "$poe/beer", clear
foreach v in q pb pl pr i {
    gen l`v' = ln(`v')
}
constraint 1 lpb + lpl + lpr + li = 0
cnsreg lq lpb lpl lpr li, c(1)
pex ex6_9

* Examples 6.10-6.12  Omitted and irrelevant variables (family income)
use "$poe/edu_inc", clear
gen lfaminc = ln(faminc)
regress lfaminc hedu wedu
pex ex6_10_full
regress lfaminc hedu
pex ex6_10_omit
correlate hedu wedu
psc ex6_10_corr r(rho)
regress lfaminc hedu wedu kl6
pex ex6_11
regress lfaminc hedu wedu kl6 xtra_x5 xtra_x6
pex ex6_12
* Model selection criteria (modelsel): R2, adjusted R2, AIC and SC
local s = 0
foreach spec in "hedu" "hedu wedu" "hedu wedu kl6" "hedu wedu kl6 xtra_x5 xtra_x6" {
    local ++s
    quietly regress lfaminc `spec'
    psc ex6_12_sel`s'_r2 e(r2)
    psc ex6_12_sel`s'_r2a e(r2_a)
    psc ex6_12_sel`s'_aic ln(e(rss)/e(N)) + 2*e(rank)/e(N)
    psc ex6_12_sel`s'_sc ln(e(rss)/e(N)) + e(rank)*ln(e(N))/e(N)
}

* Example 6.14  RESET
regress lfaminc hedu wedu kl6
predict yhat, xb
gen yhat2 = yhat^2
gen yhat3 = yhat^3
regress lfaminc hedu wedu kl6 yhat2
test yhat2
psc ex6_14_f1 r(F)
regress lfaminc hedu wedu kl6 yhat2 yhat3
test yhat2 yhat3
psc ex6_14_f2 r(F)
regress faminc hedu wedu kl6
estat ovtest
psc ex6_14_ovtest r(F)

* Example 6.13  Collinearity: Koop-Tobias wages
use "$poe/koop_tobias_87", clear
gen lwage = ln(wage)
reg lwage educ exper c.exper#c.exper
pex ex6_13_a
reg lwage educ exper c.exper#c.exper score
pex ex6_13_b

* Example 6.15  Prediction at price = 6, advert = 1.9
use "$poe/andy", clear
reg sales price advert c.advert#c.advert
lincom _cons + 6*price + 1.9*advert + 3.61*c.advert#c.advert
plc ex6_15
psc ex6_15_sef sqrt(r(se)^2 + e(rss)/e(df_r))

* Example 6.16  Model selection for house prices (AIC, SC, out-of-sample RMSE)
use "$poe/br5", clear
gen lprice = ln(price)
local s = 0
foreach spec in "sqft age" "sqft age c.age#c.age" "sqft c.sqft#c.sqft age" ///
    "sqft age c.age#c.sqft" "sqft age c.age#c.age c.sqft#c.sqft" ///
    "sqft age c.age#c.age c.age#c.sqft" "sqft c.sqft#c.sqft age c.age#c.sqft" ///
    "age c.age#c.age sqft c.sqft#c.sqft c.age#c.sqft" {
    local ++s
    quietly regress lprice `spec'
    psc ex6_16_m`s'_aic ln(e(rss)/e(N)) + 2*e(rank)/e(N)
    psc ex6_16_m`s'_sc ln(e(rss)/e(N)) + e(rank)*ln(e(N))/e(N)
    quietly regress lprice `spec' in 1/800
    tempvar yh sq
    quietly predict `yh', xb
    quietly gen `sq' = (lprice - `yh')^2
    quietly summarize `sq' in 801/900
    psc ex6_16_m`s'_rmse sqrt(r(mean))
}

* Example 6.17  Collinearity in the rice production function
use "$poe/rice5", clear
foreach v in area fert labor prod {
    gen l`v' = ln(`v')
}
reg lprod larea llabor lfert if year==1994
pex ex6_17_1994
estat vif
forvalues i = 1/3 {
    psc ex6_17_1994_vif_`r(name_`i')' r(vif_`i')
}
constraint 1 larea + llabor + lfert = 1
cnsreg lprod larea llabor lfert if year==1994, c(1)
pex ex6_17_cns
reg lprod larea llabor lfert
pex ex6_17_all
estat vif
forvalues i = 1/3 {
    psc ex6_17_all_vif_`r(name_`i')' r(vif_`i')
}

* Example 6.18  Influential observations in the house price equation
use "$poe/br5", clear
gen lprice = ln(price)
reg lprice sqft age c.age#c.age
pex ex6_18
predict dfb_sqft, dfbeta(sqft)
predict dfb_age, dfbeta(age)
predict dfb_age2, dfbeta(c.age#c.age)
predict student_res, rstudent
predict lever, leverage
predict dffits, dfits
psum ex6_18_infl dfb_sqft dfb_age dfb_age2 student_res lever dffits

* Examples 6.19-6.20  Nonlinear least squares
use "$poe/nlls", clear
nl (y = {b}*x1 + {b}^2*x2), variables(x1 x2)
pall ex6_19
use "$poe/steel", clear
nl (eaf = {alpha}/(1 + exp(-{beta}-{delta}*t))), variables(eaf t)
pall ex6_20_nl
nlcom -_b[beta:_cons]/_b[delta:_cons]
pnl ex6_20
parity_close
