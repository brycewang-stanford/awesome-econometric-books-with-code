* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 7 --
* preparing the data (ch07.do).
clear all
do cir_setup.do
parity_open ch07

circsv parks_metadata_raw
local out
forvalues y = 2015/2021 {
    forvalues m = 0/1 {
        quietly count if year == `y' & mkemhmorn == `m'
        if r(N) > 0 local out `out' y`y'_`m' `r(N)'
    }
}
pnum ex7_1 `out'

keep date mkemhmorn wdw_ticket_season wdwmaxtemp mkclose
rename (date mkemhmorn wdw_ticket_season wdwmaxtemp mkclose) ///
    (park_date park_extra_magic_morning park_ticket_season park_temperature_high park_close)
keep if substr(park_date, 1, 4) == "2018"
gen month = real(substr(park_date, 6, 2))
tempfile pm
save `pm'
local out
forvalues m = 1/12 {
    quietly summarize park_extra_magic_morning if month == `m'
    local out `out' m`m' `r(mean)'
}
pnum ex7_3 `out'
local out
foreach s in peak regular value {
    forvalues m = 1/12 {
        quietly count if month == `m' & park_ticket_season == "`s'"
        local out `out' `s'_m`m' `r(N)'
    }
}
pnum ex7_4 `out'
levelsof park_close, local(cl)
local out
foreach c of local cl {
    quietly count if park_close == `c'
    local out `out' c`c' `r(N)'
}
pnum ex7_5 `out'

* the outcome from the raw wait times
circsv seven_dwarfs_train
local nraw = _N
drop if wait_minutes_actual < 0
local nkept = _N
keep if substr(park_date, 1, 4) == "2018"
gen double dt = clock(wait_datetime, "YMDhms")
gen hour = hh(dt)
collapse (mean) wait_minutes_posted_avg = wait_minutes_posted ///
    wait_minutes_actual_avg = wait_minutes_actual, by(park_date hour)
keep if hour == 9
quietly summarize wait_minutes_posted_avg
local psum = r(sum)
quietly summarize wait_minutes_actual_avg
local asum = r(sum)
quietly count if missing(wait_minutes_posted_avg)
local pna = r(N)
quietly count if missing(wait_minutes_actual_avg)
pnum ex7_2 n_raw `nraw' n_kept `nkept' days `=_N' posted_sum `psum' actual_sum `asum' ///
    posted_na `pna' actual_na `r(N)'

merge 1:1 park_date using `pm'
quietly count if _merge == 2
local miss = r(N)
keep if _merge != 2
local out missing_days `miss'
foreach c in 59400 75600 {
    forvalues e = 0/1 {
        quietly count if park_close == `c' & park_extra_magic_morning == `e'
        local out `out' c`c'_`e' `r(N)'
    }
}
forvalues e = 0/1 {
    quietly count if park_temperature_high < 60 & park_extra_magic_morning == `e'
    local out `out' cold`e' `r(N)'
}
pnum ex7_6 `out'

* positivity by binned confounders: temperature in three equal-width bins
* (R's cut(breaks = 3)), closing time early / standard / late
quietly summarize park_temperature_high
local lo = r(min)
local hi = r(max)
local d = (`hi' - `lo')/3
local b1 = `lo' + `d'
local b2 = `lo' + 2*`d'
gen tb = cond(park_temperature_high <= `b1', 1, cond(park_temperature_high <= `b2', 2, 3))
gen h = floor(park_close/3600)
gen cb = cond(h > 12 & h < 19, 1, cond(h >= 19 & h < 24, 2, 3))
local out
forvalues c = 1/3 {
    forvalues b = 1/3 {
        foreach s in peak regular value {
            quietly summarize park_extra_magic_morning if cb == `c' & tb == `b' & park_ticket_season == "`s'"
            local v = cond(r(N) == 0, 0, r(mean))
            local out `out' p`c'_`b'_`s' `v'
        }
    }
}
pnum ex7_7 `out'

parity_close
