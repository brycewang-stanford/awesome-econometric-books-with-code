* Principles of Econometrics (5th ed.), Chapter 5: the multiple regression
* model -- Stata reference run of chap05.do (Adkins and Hill). Interaction
* terms are listed as patsy orders them (single factors before products).
clear all
do poe_setup.do
parity_open ch05

* Examples 5.1-5.3  Big Andy's Burger Barn
use "$poe/andy", clear
psum ex5_1 sales price advert
regress sales price advert
pex ex5_2
margins, at(price = 5.50 advert = 1.2)
pmg ex5_2_pred
psc ex5_3_sighat2 e(rss)/e(df_r)
generate sales_star = sales * 1000
generate price_star = price * 100
regress sales_star price_star advert
pex ex5_2_star

* Example 5.4  Frisch-Waugh-Lovell
quietly regress sales price
predict sales_resid, resid
quietly regress advert price
predict advert_resid, resid
regress sales_resid advert_resid, noconst
pex ex5_4_fwl

* Example 5.5  The covariance matrix of the estimates
quietly regress sales price advert
matrix V = e(V)
psc ex5_5_var_b1 V[3,3]
psc ex5_5_var_b2 V[1,1]
psc ex5_5_var_b3 V[2,2]
psc ex5_5_cov_b1_b2 V[3,1]
psc ex5_5_cov_b1_b3 V[3,2]
psc ex5_5_cov_b2_b3 V[1,2]

* Example 5.6  Interval estimates
foreach v in price advert {
    psc ex5_6_`v'_lb _b[`v'] - invttail(e(df_r),.025)*_se[`v']
    psc ex5_6_`v'_ub _b[`v'] + invttail(e(df_r),.025)*_se[`v']
}

* Example 5.7  Interval estimate for a change in sales
lincom -0.4*price+0.8*advert, level(90)
plc ex5_7
psc ex5_7_lb r(lb)
psc ex5_7_ub r(ub)

* Examples 5.8-5.12  Tests
psc ex5_8_t _b[price]/_se[price]
psc ex5_8_p 2*ttail(e(df_r), abs(_b[price]/_se[price]))
psc ex5_9_t _b[advert]/_se[advert]
psc ex5_10_p 1-ttail(e(df_r), _b[price]/_se[price])
psc ex5_11_t (_b[advert]-1)/_se[advert]
psc ex5_11_p ttail(e(df_r), (_b[advert]-1)/_se[advert])
lincom -0.2*price-0.5*advert
plc ex5_12
psc ex5_12_p ttail(e(df_r), r(estimate)/r(se))

* Example 5.14  A quadratic in advertising
regress sales price advert c.advert#c.advert
pex ex5_14
margins, dydx(advert) at(advert=(.5 2))
pmg ex5_14_me

* Example 5.15  Interaction of education and experience
use "$poe/cps5_small", clear
regress wage educ exper c.educ#c.exper
pex ex5_15
margins, dydx(exper) at(educ=(8 16 20))
pmg ex5_15_me

* Example 5.16  A log wage equation with a quadratic in experience
generate lwage = ln(wage)
regress lwage educ exper c.exper#c.exper c.educ#c.exper
pex ex5_16
margins, dydx(exper) at(educ=(8 16) exper=(0 20))
pmg ex5_16_me_exper
margins, dydx(educ) at(educ=(8 16) exper=(0 20))
pmg ex5_16_me_educ

* Examples 5.17-5.18  Optimal advertising; the peak of the wage-experience profile
use "$poe/andy", clear
qui regress sales price c.advert##c.advert
nlcom (1-_b[advert])/(2*_b[c.advert#c.advert])
pnl ex5_17
use "$poe/cps5_small", clear
gen lwage = ln(wage)
qui regress lwage educ exper c.exper#c.exper c.educ#c.exper
nlcom (-_b[exper]-_b[c.educ#c.exper]*16)/(2*_b[c.exper#c.exper])
pnl ex5_18

* Examples 5.19-5.20  Nonlinear functions of the parameters (mc20)
use "$poe/mc20", clear
reg y x
pex ex5_19_reg
nlcom exp(_b[x]/10)
pnl ex5_19
nlcom _b[_cons]/_b[x]
pnl ex5_20

* Appendix 5C  Monte Carlo with skewed errors: e = 50*(chi2(4) - 4)/sqrt(8)
import delimited using "$poe/mc_ch05_chi2.csv", clear asdouble
gen double x = cond(i > 20, 20, 10)
gen double y = 100 + 10*x + 50*(u - 4)/sqrt(8)
statsby b1r=_b[_cons] b2r=_b[x] sig2r=(e(rmse)^2) se2r=_se[x], by(rep) clear nodots: regress y x
scalar tc975 = invttail(38, .025)
gen cover = (b2r - tc975*se2r < 10) & (10 < b2r + tc975*se2r)
gen reject = (b2r-10)/se2r > invttail(38, .05)
gen close = (9 <= b2r) & (b2r <= 11)
gen g1hat = exp(b2r/10)
gen seg1 = se2r*exp(b2r/10)*.1
gen coverg1 = (g1hat - tc975*seg1 <= exp(1)) & (exp(1) <= g1hat + tc975*seg1)
gen rejectg1 = abs((g1hat - exp(1))/seg1) > invttail(38, .025)
gen g2hat = b1r/b2r
foreach v in b1r b2r sig2r cover reject close g1hat seg1 coverg1 rejectg1 g2hat {
    summarize `v'
    psc ex5c_1_`v' r(mean)
}
parity_close
