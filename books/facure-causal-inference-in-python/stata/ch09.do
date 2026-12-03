* Facure, Causal Inference in Python, Chapter 9 -- Synthetic Control (ch09.do).
* Needs synth (ssc install synth). synth divides each predictor by its standard
* deviation across units before it applies V; customV() = those variances gives
* plain constrained least squares. e(W_weights) is rounded to three decimals, and
* the Python script rounds the same way.
clear all
do cip_setup.do
parity_open ch09

* scw <trunit> <trperiod> <periods...>: synthetic control of unit <trunit> on the
* outcome y in <periods> (data: unit, t, y); weights in matrix W
capture program drop scw
program define scw
    gettoken tr 0 : 0
    gettoken tp 0 : 0
    local preds
    local v
    foreach k of local 0 {
        quietly summarize y if t == `k'
        local preds `preds' y(`k')
        local v `v' `=r(Var)'
    }
    quietly synth y `preds', trunit(`tr') trperiod(`tp') customV(`v')
    matrix W = e(W_weights)
end

* synthetic series of unit 99 from W, as variable syn (one row per t)
capture program drop scseries
program define scseries
    preserve
    quietly gen double w = 0
    forvalues r = 1/`=rowsof(W)' {
        quietly replace w = W[`r', 2] if unit == W[`r', 1]
    }
    quietly gen double wy = w*y
    collapse (sum) syn = wy, by(t)
    tempfile s
    quietly save `s'
    restore
    capture drop syn
    quietly merge m:1 t using `s', nogenerate
end

cipcsv online_mkt.csv
gen double app_download_pct = 100*app_download/population
encode city, gen(cid)
egen t = group(date)
gen byte tr_post = treated*post
tempfile full
save `full'

* ---- unconstrained regression on the donors
keep t cid app_download_pct treated
quietly levelsof cid if treated, local(trids)
quietly levelsof cid if !treated, local(coids)
drop treated
reshape wide app_download_pct, i(t) j(cid)
gen double tr = 0
foreach c of local trids {
    replace tr = tr + app_download_pct`c'/3
}
local donors
foreach c of local coids {
    local donors `donors' app_download_pct`c'
}
regress tr `donors' if t <= 61, noconstant
pex ex9_1
predict double y0
gen double gap = tr - y0
quietly summarize gap if t > 61
pnum ex9_2 att r(mean)

* ---- synth data: donors plus the treated average as unit 99
use `full', clear
keep if !treated
keep cid t app_download_pct city
rename (cid app_download_pct) (unit y)
tempfile donors
save `donors'
use `full', clear
keep if treated
collapse (mean) y = app_download_pct, by(t)
gen unit = 99
append using `donors'
tsset unit t
gen double ytr = y if unit == 99
bysort t (unit): egen double trv = max(ytr)
drop ytr

numlist "1/61"
scw 99 62 `r(numlist)'
local out
forvalues r = 1/`=rowsof(W)' {
    if W[`r', 2] > 0 {
        quietly levelsof city if unit == W[`r', 1], local(nm) clean
        local out `out' w_`nm' `=W[`r', 2]'
    }
}
pnum ex9_3 `out'
matrix Wsc = W
scseries
gen double gap = trv - syn
quietly summarize gap if t > 61 & unit == 99
pnum ex9_4 att r(mean)

* ---- debiased SC: hold out blocks of 20 pre-period dates
local atts
forvalues b = 1/3 {
    local lo = 2 + (`b' - 1)*20
    local hi = `lo' + 19
    local keep
    forvalues k = 1/61 {
        if `k' < `lo' | `k' > `hi' local keep `keep' `k'
    }
    scw 99 62 `keep'
    scseries
    capture drop g
    gen double g = trv - syn
    quietly summarize g if unit == 99 & t >= `lo' & t <= `hi'
    local bias = r(mean)
    quietly summarize g if unit == 99 & t > 61
    local a`b' = r(mean) - `bias'
}
local att = (`a1' + `a2' + `a3')/3
local sd = sqrt(((`a1' - `att')^2 + (`a2' - `att')^2 + (`a3' - `att')^2)/2)
local se = sqrt(1 + 3*20/61)*`sd'/sqrt(3)
pnum ex9_5 att1 `a1' att2 `a2' att3 `a3' att `att' se `se'

* ---- time weights: dates are the units, the 47 donors the periods
use `donors', clear
egen k = group(unit)
bysort k: egen double pm = mean(cond(t > 61, y, .))
keep if t <= 61
bysort t: egen double mt = mean(y)
gen double yd = y - mt
preserve
keep k pm
duplicates drop
quietly summarize pm
gen double yd = pm - r(mean)
gen t = 99
tempfile target
save `target'
restore
append using `target'
keep t k yd
rename (t k yd) (unit t y)
* one dummy period after the fit window
expand 2 if t == 1, gen(dup)
replace t = 48 if dup
replace y = 0 if dup
drop dup
tsset unit t
numlist "1/47"
scw 99 48 `r(numlist)'
matrix Wt = W

* ---- SC as weighted regression, and the book's SDID
use `full', clear
gen double unit_weight = 0.06
forvalues r = 1/`=rowsof(Wsc)' {
    quietly replace unit_weight = Wsc[`r', 2] if cid == Wsc[`r', 1]
}
regress app_download_pct tr_post i.t [aweight = unit_weight] if unit_weight >= 1e-10
pcoef ex9_6 tr_post=tr_post

gen double time_weight = 0.5
local out
forvalues r = 1/`=rowsof(Wt)' {
    quietly replace time_weight = Wt[`r', 2] if t == Wt[`r', 1]
    if Wt[`r', 2] > 0 {
        quietly levelsof date if t == Wt[`r', 1], local(dd) clean
        local out `out' l`=subinstr("`dd'", "-", "", .)' `=Wt[`r', 2]'
    }
}
pnum ex9_7 `out'
gen double weight = time_weight*unit_weight
regress app_download_pct c.treated##c.post [aweight = weight] if weight > 1e-10
pcoef ex9_8 treated:post=c.treated#c.post

parity_close
