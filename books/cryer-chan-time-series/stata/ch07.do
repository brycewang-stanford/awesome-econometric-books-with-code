* Cryer and Chan (2nd ed.), Chapter 7 -- Parameter estimation (ch07.do).
* ma1.3.s and ma1.4.s are drawn by ch07_estimation.py (run it first).
clear all
do tsa_setup.do
parity_open ch07

capture program drop mom
program define mom, rclass
    * the book's estimate.ma1.mom
    args v
    quietly corrgram `v', lags(1)
    local r = r(ac1)
    return scalar theta = cond(abs(`r') < .5, (-1 + sqrt(1 - 4*(`r')^2)) / (2*`r'), .)
end

* Exhibit 7.1 -- method of moments, MA(1)
tsaload ma1_2_s
mom ma1_2_s
local m12 = r(theta)
tsaload ma1_1_s
mom ma1_1_s
local m11 = r(theta)
simload ma1_4_s
mom ma1_4_s
pnum ex7_1_mom ma1_2 `m12' ma1_1 `m11' ma1_4 r(theta)

* Exhibit 7.1 -- conditional sum of squares, MA(1) without a mean: R's
* method="CSS" sets e_0 = 0 and uses every observation, as arima, condition
arima ma1_4_s, ma(1) noconstant condition $tight
parima ex7_1_css_ma1_4

* Exhibits 7.2-7.5 -- Yule-Walker, OLS (demeaned), ML
foreach s in ar1 ar1_2 ar2 color {
    local f = cond("`s'" == "color", "color", "`s'_s")
    local p = cond("`s'" == "ar2", 2, 1)
    tsaload `f'
    pyw ex7_2_yw_`s' `f' `p'
    quietly summarize `f'
    generate double xd = `f' - r(mean)
    regress xd L(1/`p').xd
    pex ex7_3_ols_`s'
    arima `f', ar(1/`p') $tight
    parima ex7_4_mle_`s'
}

* Exhibit 7.4 -- ARMA(1,1)
tsaload arma11_s
arima arma11_s, ar(1) ma(1) $tight
parima ex7_6_arma11

* Exhibit 7.6 -- ARMA(1,1) by Stata's conditional likelihood
arima arma11_s, ar(1) ma(1) condition $tight
parima ex7_6_arma11_cond

* Exhibit 7.8 -- hare AR(3)
tsaload hare
generate double sh = sqrt(hare)
arima sh, ar(1/3) $tight
parima ex7_7_hare_ar3

* Exhibit 7.9 -- log oil IMA(1,1)
tsaload oil_price
generate double lo = ln(oil_price)
arima D.lo, ma(1) noconstant $tight
parima ex7_9_oil_ima

* Exhibit 7.9 -- the same by conditional sum of squares
arima D.lo, ma(1) noconstant condition $tight
parima ex7_9_oil_css

parity_close
