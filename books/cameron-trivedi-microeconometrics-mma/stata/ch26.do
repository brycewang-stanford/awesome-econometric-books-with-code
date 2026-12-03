* Cameron and Trivedi, Chapter 26 -- measurement error (mma26p1melogit.do):
* attenuation bias in a logit model, Table 26.1. The draws are the shared
* ones of mma_sim.py (xstar uniform, z standard normal, u uniform), the
* same for every noise level.
clear all
do mma_setup.do
parity_open ch26

import delimited using "$mma/mc_ch26_logit.csv", clear asdouble
sort rep i
gen y = (1 + 2*xstar + ln(u/(1-u)) > 0)
logit y xstar if rep == 1
pex sec26_5_logit_true

local labs 0 004 025 1 4 9
local ratios 0 .04 .25 1 4 9
tempname sim
tempfile res
postfile `sim' double(rep q b1 b2) using `res'
* (blocks of 100 samples are copied to a frame: -logit ... in- on the full
* 1,000,000-row dataset is slow)
gen int blk = ceil(rep/100)
forvalues k = 1/10 {
    capture frame drop blk
    frame put if blk == `k', into(blk)
    frame blk {
        gen double x = .
        forvalues q = 1/6 {
            local ratio : word `q' of `ratios'
            quietly replace x = xstar + sqrt(`ratio'/12)*z
            forvalues j = 1/100 {
                local a = (`j' - 1)*1000 + 1
                local b = `j'*1000
                quietly logit y x in `a'/`b'
                post `sim' ((`k' - 1)*100 + `j') (`q') (_b[_cons]) (_b[x])
            }
        }
    }
}
frame drop blk
postclose `sim'
use `res', clear
forvalues q = 1/6 {
    local lab : word `q' of `labs'
    quietly summarize b1 if q == `q'
    local m1 : di %21.0g r(mean)
    quietly summarize b2 if q == `q'
    pnum sec26_5_noise_`lab' cons `m1' x r(mean)
}
table q, statistic(mean b1 b2)

parity_close
