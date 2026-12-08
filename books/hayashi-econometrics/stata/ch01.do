* Hayashi, Econometrics, Chapter 1: Nerlove (1963), returns to scale (ch01.do).
clear all
do hy_setup.do
parity_open ch01

import delimited using "$csv/nerlove.csv", clear asdouble
gen double ltc = ln(total_cost)
gen double lq = ln(output)
gen double lpl = ln(price_labor)
gen double lpk = ln(price_capital)
gen double lpf = ln(price_fuel)
gen double ltc_pf = ln(total_cost/price_fuel)
gen double lpl_pf = ln(price_labor/price_fuel)
gen double lpk_pf = ln(price_capital/price_fuel)
gen double ltc_q = ln(total_cost/output)
gen double lqsq = lq^2

psum sec1_7_summ total_cost output price_labor price_fuel price_capital

* 1.7.4 unrestricted
regress ltc lq lpl lpk lpf
pex sec1_7_u
local r2u = e(r2)
local ssru = e(rss)
local dfu = e(df_r)
psc sec1_7_rts 1/_b[lq]
test lpk = 0
psc sec1_7_tpk r(F)
test lpl + lpk + lpf = 1
psc sec1_7_homog r(F)

* 1.7.6 restricted
regress ltc_pf lq lpl_pf lpk_pf
pex sec1_7_r
local ssrr = e(rss)
local dfr = e(df_r)
psc sec1_7_fssr ((`ssrr' - `ssru')/(`dfr' - `dfu'))/(`ssru'/`dfu')
test lq = 1
psc sec1_7_crs r(F)

* R2 detour
regress ltc_q lq lpl lpk lpf
pex sec1_7_scale
pnum sec1_7_r2 r2_tc `r2u' r2_tc_q e(r2)

* (e) five groups of 29 in file order
gen g = floor((_n - 1)/29) + 1
local ssrg = 0
forvalues k = 1/5 {
    regress ltc_pf lq lpl_pf lpk_pf if g == `k'
    pex ex1_1e_g`k'
    local rts`k' = 1/_b[lq]
    local ssrg = `ssrg' + e(rss)
}
pnum ex1_1e_rts rts1 `rts1' rts2 `rts2' rts3 `rts3' rts4 `rts4' rts5 `rts5'

* (f) Chow test
psc ex1_1f_chow ((`ssrr' - `ssrg')/16)/(`ssrg'/(_N - 20))

* (g) group intercepts and output elasticities, common price coefficients
forvalues k = 1/5 {
    gen double d`k' = (g == `k')
    gen double lq`k' = d`k' * lq
}
regress ltc_pf d1 d2 d3 d4 d5 lq1 lq2 lq3 lq4 lq5 lpl_pf lpk_pf, noconstant
pex ex1_1g
local ssrgm = e(rss)
test (lq1 = lq2) (lq2 = lq3) (lq3 = lq4) (lq4 = lq5)
psc ex1_1g_equal r(F)
psc ex1_1g_vs_groups ((`ssrgm' - `ssrg')/8)/(`ssrg'/(_N - 20))

* (h) (log Q)^2
regress ltc_pf lq lqsq lpl_pf lpk_pf
pex ex1_1h
local b2 = _b[lq]
local b3 = _b[lqsq]
forvalues k = 1/5 {
    quietly summarize lq if g == `k'
    local h`k' = 1/(`b2' + 2*`b3'*r(mean))
}
pnum ex1_1h_rts rts1 `h1' rts2 `h2' rts3 `h3' rts4 `h4' rts5 `h5'

parity_close
