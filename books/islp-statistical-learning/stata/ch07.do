* ISLP, lab of Chapter 7 (moving beyond linearity) -- Stata reference run (ch07.do).
clear all
do isl_setup.do
parity_open ch07

use "$isl/Wage.dta", clear
mata: isl_store(isl_poly(st_data(., "age"), 5), "p")
regress wage p1-p4
pex sec7_8_1_poly4

* anova_lm: F of each model against the next, residual variance of the last
capture program drop anovaf
program define anovaf
    args id fixed dmax
    forvalues d = 1/`dmax' {
        quietly regress wage `fixed' p1-p`d'
        local rss`d' = e(rss)
        local df`d' = e(df_r)
    }
    local args
    forvalues d = 2/`dmax' {
        local F = (`rss`=`d'-1'' - `rss`d'') / (`df`=`d'-1'' - `df`d'') / (`rss`dmax'' / `df`dmax'')
        local args `args' F`=`d'-1' `F'
    }
    pnum `id' `args'
end
anovaf sec7_8_1_anova "" 5
anovaf sec7_8_1_anova_educ "i.education" 3

generate double high = wage > 250
logit high p1-p4
pex sec7_8_1_logit

* pd.cut(age, 4): equal-width bins, closed on the right
quietly summarize age
local w = (r(max) - r(min)) / 4
generate byte bin = 1 + (age > r(min) + `w') + (age > r(min) + 2*`w') + (age > r(min) + 3*`w')
regress wage ibn.bin, noconstant
pex sec7_8_1_cut

* cubic B-splines, knots 25 40 60, boundary knots at the range of age
quietly summarize age
local lo = r(min)
local hi = r(max)
mata: B = isl_bspline(st_data(., "age"), (J(1, 4, `lo'), 25, 40, 60, J(1, 4, `hi')), 3); isl_store(B[., 2..cols(B)], "bs")
regress wage bs1-bs6
pex sec7_8_2_bs

* degree-0 B-splines at the quartiles (type 7)
mata: a = st_data(., "age"); q = (isl_q7(a, .25), isl_q7(a, .5), isl_q7(a, .75)); B = isl_bspline(a, (`lo', q, `hi'), 0); isl_store(B[., 2..cols(B)], "step")
regress wage step1-step3
pex sec7_8_2_bs0

* natural cubic spline, df = 5: restricted cubic splines with knots at the
* range and the 20/40/60/80% quantiles span the same functions
mata: st_local("kn", invtokens(strofreal((`lo', isl_q7(a, .2), isl_q7(a, .4), isl_q7(a, .6), isl_q7(a, .8), `hi'), "%21.0g")))
mkspline ns = age, cubic knots(`kn')
regress wage ns*
local r2 = e(r2)
local N = _N
set obs `=`N' + 7'
forvalues j = 1/7 {
    quietly replace age = 10 + 10*`j' in `=`N' + `j''
}
drop ns*
mkspline ns = age, cubic knots(`kn')
predict double fit, xb
local args
forvalues j = 1/7 {
    local args `args' fit_age`=10 + 10*`j'' fit[`=`N' + `j'']
}
pnum sec7_8_2_ns5 r2 `r2' `args'
drop in `=`N' + 1'/l
drop fit ns*

* least-squares GAM: ns(age, df=4) + ns(year, df=5) + education dummies, no intercept
mata: st_local("ka", invtokens(strofreal((`lo', isl_q7(a, .25), isl_q7(a, .5), isl_q7(a, .75), `hi'), "%21.0g")))
mata: yr = st_data(., "year"); st_local("ky", invtokens(strofreal((min(yr), isl_q7(yr, .2), isl_q7(yr, .4), isl_q7(yr, .6), isl_q7(yr, .8), max(yr)), "%21.0g")))
mkspline na = age, cubic knots(`ka')
mkspline ny = year, cubic knots(`ky')
regress wage na* ny* ibn.education, noconstant
local rss = e(rss)
generate double y2 = wage^2
quietly summarize y2
local r2u = 1 - `rss' / r(sum)
* partial effect of age: 100 ages, the other columns at their means
foreach v of varlist ny* {
    quietly summarize `v'
    local m_`v' = r(mean)
}
forvalues e = 1/5 {
    quietly count if education == `e'
    local m_e`e' = r(N) / _N
}
local N = _N
set obs `=`N' + 100'
quietly summarize age in 1/`N'
local amin = r(min)
local amax = r(max)
quietly replace age = `amin' + (`amax' - `amin') * (_n - `N' - 1) / 99 in `=`N' + 1'/l
drop na*
mkspline na = age, cubic knots(`ka')
generate double pa = 0 in `=`N' + 1'/l
foreach v of varlist na* {
    quietly replace pa = pa + _b[`v'] * `v' in `=`N' + 1'/l
}
foreach v of varlist ny* {
    quietly replace pa = pa + _b[`v'] * `m_`v'' in `=`N' + 1'/l
}
forvalues e = 1/5 {
    quietly replace pa = pa + _b[`e'.education] * `m_e`e'' in `=`N' + 1'/l
}
quietly summarize pa
quietly replace pa = pa - r(mean)
quietly summarize pa
local pmax = r(max)
pnum sec7_8_3_gam_bh r2_uncentered `r2u' rss `rss' partial_first pa[`=`N' + 1'] partial_last pa[`=`N' + 100'] partial_max `pmax'

parity_close
