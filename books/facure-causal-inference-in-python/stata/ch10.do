* Facure, Causal Inference in Python, Chapter 10 -- Geo and Switchback
* Experiments (ch10.do). Needs synth (ssc install synth).
clear all
do cip_setup.do
parity_open ch10

* scw <trunit> <trperiod> <periods...>: synthetic control on y in <periods>,
* plain least squares (customV = predictor variances); weights in matrix W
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

* geosc <id>: SC with intercept of the national average on the cities with
* use == 1 (both sides demeaned over the 61 dates); exports weights > 0 and the
* intercept; leaves st == 1 on the cities with positive weight
capture program drop geosc
program define geosc
    args id
    preserve
    keep if use
    bysort cid: egen double m = mean(app_download)
    gen double y = app_download - m
    keep cid t y
    rename cid unit
    tempfile d
    save `d'
    restore, preserve
    collapse (first) yavg, by(t)
    quietly summarize yavg
    gen double y = yavg - r(mean)
    gen unit = 99
    keep unit t y
    append using `d'
    expand 2 if t == 1, gen(dup)
    replace t = 62 if dup
    replace y = 0 if dup
    drop dup
    tsset unit t
    numlist "1/61"
    scw 99 62 `r(numlist)'
    restore
    quietly summarize yavg
    local a = r(mean)
    local out
    capture drop st
    gen byte st = 0
    forvalues r = 1/`=rowsof(W)' {
        if W[`r', 2] > 0 {
            quietly summarize app_download if cid == W[`r', 1]
            local a = `a' - W[`r', 2]*r(mean)
            quietly levelsof city if cid == W[`r', 1], local(nm) clean
            local out `out' w_`nm' `=W[`r', 2]'
            quietly replace st = 1 if cid == W[`r', 1]
        }
    }
    pnum `id' `out' intercept `a'
end

* ---- geo experiments: sample size
cipcsv online_mkt.csv
keep if post == 0
quietly summarize app_download
local dd = r(mean)*0.05
preserve
collapse (mean) app_download, by(city)
quietly summarize app_download
local s2 = r(Var)
restore
local n = ceil(`s2'*16/`dd'^2)
pnum ex10_1 detectable_diff `dd' sigma_2 `s2' n `n'

* ---- synthetic treatment and control
encode city, gen(cid)
egen t = group(date)
quietly summarize population if t == 1
gen double f = population/r(sum)
gen double fy = f*app_download
bysort t: egen double yavg = total(fy)
* the five cities np.random.seed(1); np.random.choice(geos, 5) draws
gen byte use = inlist(city, "manaus", "recife", "sao_bernardo_do_campo", "salvador", "aracaju")
geosc ex10_2
replace use = !st
geosc ex10_3

* ---- switchback: regression on lags
cipcsv sb_exp_every.csv
gen t = _n
tsset t
regress delivery_time L(0/6).d
pex ex10_4
local tau 0
local v 0
forvalues l = 0/6 {
    local tau = `tau' + _b[L`l'.d]
    local v = `v' + _se[L`l'.d]^2
    if `l' == 2 {
        local tau3 = `tau'
        local se3 = sqrt(`v')
    }
}
local se = sqrt(`v')
pnum ex10_5 tau_all `tau' se_all `se' tau_012 `tau3' se_012 `se3'

* IPW, randomised every period (m = 2, p = 0.5)
gen byte all1 = d == 1 & L.d == 1 & L2.d == 1 if t > 2
gen byte all0 = d == 0 & L.d == 0 & L2.d == 0 if t > 2
gen double ipw = delivery_time*(all1/0.5^3 - all0/0.5^3)
quietly summarize ipw
local tau_every = r(mean)

* ---- the optimal design
cipcsv sb_exp_opt.csv
gen t = _n
tsset t
gen byte rp = rand_points == "True"
gen byte k = 1 + rp + L.rp if t > 2
gen byte all1 = d == 1 & L.d == 1 & L2.d == 1 if t > 2
gen byte all0 = d == 0 & L.d == 0 & L2.d == 0 if t > 2
gen double ipw = delivery_time*(all1/0.5^k - all0/0.5^k)
quietly summarize ipw
local tau_opt = r(mean)
* variance: blocks of m = 2 periods, the first block left out
gen int block = ceil(t/2) - 2
gen byte first = mod(t, 2) == 1
gen double dfirst = d if first
collapse (sum) Y = delivery_time (max) D = dfirst, by(block)
drop if block < 0
sort block
quietly summarize block
local last = r(max)
gen double term = 8*Y^2 if block == 0 | block == `last'
replace term = 32*Y^2*(D == D[_n-1]) if block > 0 & block < `last'
quietly summarize term
local se_opt = sqrt(r(sum)/(120 - 2)^2)
pnum ex10_6 tau_every `tau_every' tau_opt `tau_opt' se_opt `se_opt'

parity_close
