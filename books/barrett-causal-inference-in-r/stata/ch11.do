* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 11 --
* the outcome model (ch11.do). Reads the resamples and the simulated data
* written by ch11_outcome_model.py.
clear all
do cir_setup.do
parity_open ch11

sd 9
local y wait_minutes_posted_avg
local t park_extra_magic_morning
logit `t' regular value park_close park_temperature_high
predict double ps, pr
gen double w_att = cond(`t', 1, ps/(1 - ps))
gen long row = _n
nnround `t' ps, ratio(1) generate(m) subclass(subclass)

regress `y' `t' if m
pex ex11_1
local th1 = _b[`t']
local se1 = _se[`t']
regress `y' `t' [aweight = w_att]
pex ex11_2
local th2 = _b[`t']
local se2 = _se[`t']
quietly summarize `y' [aweight = w_att] if `t' == 0
local m0 = r(mean)
quietly summarize `y' [aweight = w_att] if `t' == 1
pnum ex11_3 no_emm `m0' emm r(mean)

regress `y' `t' [aweight = w_att], vce(robust)
local b = _b[`t']
local s = _se[`t']*sqrt((e(N) - 2)/e(N))
pnum ex11_5 estimate `b' robust_se `s' lower `=`b' - 1.96*`s'' upper `=`b' + 1.96*`s''
regress `y' `t' [aweight = w_att], vce(hc3)
pnum ex11_6 estimate _b[`t'] std_error _se[`t']
svyset [pweight = w_att]
svy: regress `y' `t'
pex ex11_7
teffects ipw (`y') (`t' regular value park_close park_temperature_high), atet
pnum ex11_8 estimate r(table)[1,1] se r(table)[2,1]

regress `y' `t' if m, vce(cluster subclass)
pex ex11_9
margins if `t' == 1 & m, dydx(`t')
pnum ex11_10 estimate r(table)[1,1] std_error r(table)[2,1]

tempfile base
save `base'

* bootstrap of the weighted regression on the shared resamples
circsv ch11_boot sim
gen long row = _n
merge 1:1 row using `base', nogenerate
tempname P
tempfile est
postfile `P' double(b s) using `est'
forvalues r = 1/1000 {
    preserve
    quietly drop if c`r' == 0
    quietly expand c`r'
    quietly regress `y' `t' [aweight = w_att]
    post `P' (_b[`t']) (_se[`t'])
    restore
}
postclose `P'
preserve
use `est', clear
intt b s, theta(`th2') se(`se2')
pnum ex11_4 lower r(lower) estimate r(estimate) upper r(upper)
restore

* bootstrap of the matched pairs on the shared resamples of subclasses
use `base', clear
keep if m
egen long g = group(subclass)
tempfile pairs
save `pairs'
circsv ch11_gboot sim
gen long g = _n
merge 1:m g using `pairs', nogenerate
tempname Q
tempfile gest
postfile `Q' double(b s) using `gest'
forvalues r = 1/1000 {
    preserve
    quietly drop if c`r' == 0
    quietly expand c`r'
    quietly regress `y' `t'
    post `Q' (_b[`t']) (_se[`t'])
    restore
}
postclose `Q'
use `gest', clear
intt b s, theta(`th1') se(`se1')
pnum ex11_11 lower r(lower) estimate r(estimate) upper r(upper)

* non-collapsibility
circsv ch11_or sim
local out
foreach c in all 0 1 {
    local cond = cond("`c'" == "all", "1", "covariate == `c'")
    forvalues e = 0/1 {
        forvalues o = 0/1 {
            quietly count if exposure == `e' & outcome == `o' & `cond'
            local n`e'`o' = r(N)
        }
    }
    local or = `n11'*`n00'/(`n01'*`n10')
    local rr = (`n11'/(`n11' + `n10'))/(`n01'/(`n01' + `n00'))
    if "`c'" == "all" local out marginal_or `or' marginal_rr `rr'
    else {
        local or`c' `or'
        local rr`c' `rr'
    }
}
pnum ex11_12 `out' or0 `or0' or1 `or1' rr0 `rr0' rr1 `rr1'
logit outcome exposure
pex ex11_13
logit outcome exposure covariate
pex ex11_14
regress outcome exposure
pex ex11_15

* a binary outcome: weighted quasibinomial and linear probability models
use `base', clear
gen double wait_over_60 = `y' > 60
glm wait_over_60 `t' [iweight = w_att], family(binomial) scale(x2)
pex ex11_16
regress wait_over_60 `t' [aweight = w_att]
pex ex11_17

parity_close
