* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 16 --
* sensitivity analysis (ch16.do). Reads the draws written by ch16_sensitivity.py.
clear all
do cir_setup.do
parity_open ch16

* the book's fit_ipw_effect: fipw trt "ps covariates" "outcome rhs" -> r(b)
capture program drop fipw
program define fipw, rclass
    args trt ps y rhs
    tempvar p w
    quietly logit `trt' `ps'
    quietly predict double `p', pr
    quietly gen double `w' = cond(`trt', 1/`p', 1/(1 - `p'))
    quietly regress `y' `rhs' [aweight = `w']
    return scalar b = _b[`trt']
end

sd 9
local t park_extra_magic_morning
local y wait_minutes_posted_avg
local out
local j 0
foreach s in "regular value" "park_close regular value" "park_temperature_high regular value" ///
    "park_temperature_high park_close regular value" {
    local ++j
    fipw `t' "`s'" `y' `t'
    local out `out' set`j' `r(b)'
}
pnum ex16_1 `out'

* negative-control exposure: lags 1 to 63
local out
forvalues L = 1/63 {
    preserve
    foreach v in `t' park_temperature_high park_close regular value {
        quietly gen double prev_`v' = `v'[_n - `L']
    }
    quietly drop if missing(prev_`t')
    fipw prev_`t' "prev_park_temperature_high prev_park_close prev_regular prev_value" `y' "prev_`t' `t'"
    local out `out' lag`L' `r(b)'
    restore
}
pnum ex16_2 `out'

* weekends and holidays
gen double dt = date(park_date, "YMD")
gen double is_weekend = inlist(dow(dt), 0, 6)
gen double is_holiday = 0
foreach h in 2018-01-01 2018-01-15 2018-02-12 2018-02-19 2018-02-22 2018-05-28 2018-07-04 ///
    2018-09-03 2018-10-08 2018-11-11 2018-11-22 2018-12-25 {
    quietly replace is_holiday = 1 if park_date == "`h'"
}
local out
foreach v in is_weekend is_holiday {
    forvalues k = 0/1 {
        quietly count if `v' == `k'
        local out `out' `v'`k'_n `r(N)'
        quietly summarize `y' if `v' == `k', detail
        local out `out' `v'`k'_wait `r(p50)'
        quietly summarize `t' if `v' == `k'
        local out `out' `v'`k'_emm `r(mean)'
    }
}
pnum ex16_4 `out'
fipw `t' "park_temperature_high park_close regular value is_weekend is_holiday" `y' `t'
pnum ex16_5 estimate r(b)

* negative-control outcomes on all days and hours
sd all
gen long row = _n
tempfile all
save `all'
circsv ch16_universal sim
gen long row = _n
merge 1:1 row using `all', nogenerate
gen double base = park_temperature_high/150 + park_close/1500 + ///
    cond(park_ticket_season == "peak", 1, cond(park_ticket_season == "regular", 2, 3))/1000
gen double wait_time_universal = base + e1
local ps park_temperature_high park_close regular value
fipw `t' "`ps'" wait_time_universal `t'
local u1 = r(b)
replace `y' = `y' + u
replace `t' = b if u > 10
replace wait_time_universal = base + u + e2
fipw `t' "`ps'" `y' `t'
local dis = r(b)
fipw `t' "`ps'" wait_time_universal `t'
pnum ex16_3 universal `u1' disney `dis' universal_u r(b)

* tipping points: adjusted = b - delta*gamma, tipping delta = b/gamma
pnum ex16_6 effect_adjusted `=6.58 - (-0.17)*(-2.3)'
local out
forvalues k = 0/20 {
    local delta = -0.05*`k'
    local out `out' a`=`k' + 1' `=6.58 - `delta'*(-2.3)'
}
pnum ex16_7 `out'
local out
local j 0
forvalues k = 0/20 {
    forvalues g = 1/7 {
        local ++j
        local out `out' g`j' `=6.58 - (-0.05*`k')*(-`g')'
    }
}
pnum ex16_8 `out'
pnum ex16_9 tip7 `=6.58/(-7)' tip23 `=6.58/(-2.3)'

parity_close
