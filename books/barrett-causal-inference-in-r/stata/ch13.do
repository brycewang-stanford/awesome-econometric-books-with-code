* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 13 --
* g-computation (ch13.do).
clear all
do cir_setup.do
parity_open ch13

sd 9
local t park_extra_magic_morning
local x regular value park_close park_temperature_high
regress wait_minutes_posted_avg `t' `x'
pex ex13_1
regress wait_minutes_posted_avg i.`t' `x'
margins `t'
local m0 = r(table)[1,1]
local m1 = r(table)[1,2]
pnum ex13_2 mean_exposed `m1' mean_unexposed `m0' difference `=`m1' - `m0''
margins, dydx(`t')
pmg ex13_3 1
margins if `t' == 1, dydx(`t')
pmg ex13_3 2
margins if `t' == 0, dydx(`t')
pmg ex13_3 3

regress wait_minutes_posted_avg i.`t'##(c.regular c.value) park_close park_temperature_high
margins, dydx(`t')
pmg ex13_4 1
margins if `t' == 1, dydx(`t')
pmg ex13_4 2
margins if `t' == 0, dydx(`t')
pmg ex13_4 3

gen double wait_over_60 = wait_minutes_posted_avg > 60
logit wait_over_60 `t' `x'
pex ex13_5
logit wait_over_60 i.`t' `x'
margins `t'
local q0 = r(table)[1,1]
local q1 = r(table)[1,2]
pnum ex13_6 p_exposed `q1' p_unexposed `q0' rd `=`q1' - `q0'' rr `=`q1'/`q0'' ///
    odds_ratio `=(`q1'/(1 - `q1'))/(`q0'/(1 - `q0'))'
margins, dydx(`t')
pmg ex13_7 1
margins if `t' == 1, dydx(`t')
pmg ex13_7 2
margins if `t' == 0, dydx(`t')
pmg ex13_7 3
margins, at(`t' = 0)
pmg ex13_7 4
margins `t', post
nlcom ln(_b[1.`t']/_b[0.`t'])
pmg ex13_8 1
nlcom ln(_b[1.`t']/(1 - _b[1.`t'])) - ln(_b[0.`t']/(1 - _b[0.`t']))
pmg ex13_8_lnor 1

* the posted wait at 8 AM as a continuous exposure
sd 9
keep park_date wait_minutes_actual_avg
tempfile nine
save `nine'
sd 8
drop wait_minutes_actual_avg
merge 1:1 park_date using `nine', keep(master match) nogenerate
drop if missing(wait_minutes_actual_avg)
quietly summarize wait_minutes_posted_avg
local knots `r(min)'
foreach p in `=1/3' `=2/3' {
    q7 wait_minutes_posted_avg, p(`p')
    local knots `knots' `r(q)'
}
quietly summarize wait_minutes_posted_avg
local knots `knots' `r(max)'
mkspline h = wait_minutes_posted_avg, cubic knots(`knots')
regress wait_minutes_actual_avg h1 h2 h3 `t' `x'
predict double base, xb
quietly gen double ph = base + (60 - h1)*_b[h1]
quietly gen double pl = base + (30 - h1)*_b[h1]
* the spline's columns at 60 and 30 minutes
preserve
clear
set obs 2
gen double wait_minutes_posted_avg = cond(_n == 1, 60, 30)
mkspline g = wait_minutes_posted_avg, cubic knots(`knots')
local a60 = g2[1]
local a30 = g2[2]
local b60 = g3[1]
local b30 = g3[2]
restore
quietly replace ph = ph + (`a60' - h2)*_b[h2] + (`b60' - h3)*_b[h3]
quietly replace pl = pl + (`a30' - h2)*_b[h2] + (`b30' - h3)*_b[h3]
quietly summarize ph
local mh = r(mean)
quietly summarize pl
local ml = r(mean)
lincom 30*h1 + `=`a60' - `a30''*h2 + `=`b60' - `b30''*h3
pnum ex13_9 mean_high `mh' mean_low `ml' difference r(estimate) se r(se)

* a misspecified outcome model
circsv ch13_poor sim
logit x z
predict double ps, pr
gen double w = cond(x, 1/ps, 1/(1 - ps))
quietly summarize y [aweight = w] if x == 1
local a1 = r(mean)
quietly summarize y [aweight = w] if x == 0
local ipw = `a1' - r(mean)
regress y x z c.z#c.z#c.z
local good = _b[x]
regress y x z
pnum ex13_10 ipw `ipw' correct `good' wrong _b[x]

parity_close
