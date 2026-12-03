* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Appendix A --
* the bootstrap (ch25.do). Reads the data and resamples written by
* ch25_appendix_bootstrap.py.
clear all
do cir_setup.do
parity_open ch25

circsv chA_sample sim
regress y x z
pex ex25_1
gen long row = _n
tempfile base
save `base'
circsv chA_boot sim
gen long row = _n
merge 1:1 row using `base', nogenerate
tempname P
tempfile est
postfile `P' double(bx bz bc) using `est'
forvalues r = 1/1000 {
    preserve
    quietly drop if c`r' == 0
    quietly expand c`r'
    quietly regress y x z
    post `P' (_b[x]) (_b[z]) (_b[_cons])
    restore
}
postclose `P'
use `est', clear
local out
foreach v in x z c {
    local term = cond("`v'" == "c", "cons", "`v'")
    q7 b`v', p(0.025)
    local lo = r(q)
    q7 b`v', p(0.975)
    local hi = r(q)
    quietly summarize b`v'
    local out `out' `term'_lower `lo' `term'_estimate `r(mean)' `term'_upper `hi'
}
pnum ex25_2 `out'

* three intervals for the mean of one sample of 200
circsv chA_s8 sim
quietly summarize x
local theta = r(mean)
local se = r(sd)/sqrt(r(N))
local n = r(N)
local sum = r(sum)
* jackknife means and the acceleration
gen double loo = (`sum' - x)/(`n' - 1)
quietly summarize loo
gen double dev = r(mean) - loo
gen double d2 = dev^2
gen double d3 = dev^3
quietly summarize d2
local s2 = r(sum)
quietly summarize d3
local acc = r(sum)/(6*`s2'^1.5)
gen long row = _n
save `base', replace
circsv chA_s8boot sim
gen long row = _n
merge 1:1 row using `base', nogenerate
tempname Q
tempfile mest
postfile `Q' double(b s) using `mest'
forvalues r = 1/1000 {
    preserve
    quietly drop if c`r' == 0
    quietly expand c`r'
    quietly summarize x
    post `Q' (r(mean)) (r(sd)/sqrt(r(N)))
    restore
}
postclose `Q'
use `mest', clear
q7 b, p(0.025)
local plo = r(q)
q7 b, p(0.975)
local phi = r(q)
quietly summarize b
local pm = r(mean)
intt b s, theta(`theta') se(`se')
local tlo = r(lower)
local tm = r(estimate)
local thi = r(upper)
quietly count if b < `theta'
local z0 = invnormal(r(N)/_N)
local l1 = normal(`z0' + (`z0' + invnormal(0.025))/(1 - `acc'*(`z0' + invnormal(0.025))))
local l2 = normal(`z0' + (`z0' + invnormal(0.975))/(1 - `acc'*(`z0' + invnormal(0.975))))
q7 b, p(`l1')
local blo = r(q)
q7 b, p(`l2')
pnum ex25_3 pctl_lower `plo' pctl_estimate `pm' pctl_upper `phi' t_lower `tlo' t_estimate `tm' ///
    t_upper `thi' bca_lower `blo' bca_estimate `pm' bca_upper r(q)

parity_close
