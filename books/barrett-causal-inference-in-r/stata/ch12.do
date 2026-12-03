* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 12 --
* continuous exposures (ch12.do).
clear all
do cir_setup.do
parity_open ch12

sd 9
keep park_date wait_minutes_actual_avg
tempfile nine
save `nine'
sd 8
drop wait_minutes_actual_avg
merge 1:1 park_date using `nine', keep(master match) nogenerate
drop if missing(wait_minutes_actual_avg)
sort park_date

regress wait_minutes_posted_avg park_close park_extra_magic_morning park_temperature_high regular value
pex ex12_1
predict double xb, xb
predict double e, residuals
predict double h, hat
local rss = e(rss)
local n = e(N)
local p = e(df_m) + 1
gen double sig = sqrt((`rss' - e^2/(1 - h))/(`n' - `p' - 1))
quietly summarize sig
local sden = r(mean)
regress wait_minutes_posted_avg
pex ex12_2
local m = _b[_cons]
gen double e0 = wait_minutes_posted_avg - `m'
quietly gen double e02 = e0^2
quietly summarize e02
local rss0 = r(sum)
gen double sig0 = sqrt((`rss0' - e0^2/(1 - 1/`n'))/(`n' - 2))
quietly summarize sig0
local snum = r(mean)
gen double swts = normalden(wait_minutes_posted_avg, `m', `snum')/normalden(wait_minutes_posted_avg, xb, `sden')
quietly count if swts > 10
local over = r(N)
quietly summarize swts
pnum ex12_3 sigma_den `sden' sigma_num `snum' mean r(mean) min r(min) max r(max) sum r(sum) over10 `over'
local out
local j 0
forvalues i = 1/`=_N' {
    if swts[`i'] > 10 {
        local ++j
        local out `out' posted`j' `=wait_minutes_posted_avg[`i']'
        local fit`j' = xb[`i']
    }
}
forvalues k = 1/`j' {
    local out `out' fitted`k' `fit`k''
}
pnum ex12_4 `out'

parity_close
