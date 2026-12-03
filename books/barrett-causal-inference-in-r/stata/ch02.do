* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 2 --
* the whole game (ch02.do). Reads the bootstrap draws written by
* ch02_whole_game.py.
clear all
do cir_setup.do
parity_open ch02

circsv net_data
drop net
rename net_num net
tabstat malaria_risk, by(net) stat(mean) save
pnum ex2_1 no_net r(Stat1)[1,1] net r(Stat2)[1,1]
regress malaria_risk net
pex ex2_2

logit net income health temperature
pex ex2_3
predict double ps, pr
gen double wts = cond(net, 1/ps, 1/(1 - ps))
quietly summarize wts
pnum ex2_3_wts ps1 ps[1] wts1 wts[1] mean r(mean) min r(min) max r(max) sum r(sum)

regress malaria_risk net [aweight = wts]
pex ex2_4
local theta = _b[net]
local se = _se[net]
local lo = _b[net] - invttail(e(df_r), 0.025)*_se[net]
local hi = _b[net] + invttail(e(df_r), 0.025)*_se[net]
pnum ex2_4_ci lower `lo' upper `hi'

* bootstrap-t on the resamples drawn by the Python script
tempfile base
gen long row = _n
save `base'
circsv ch02_boot sim
gen long row = _n
merge 1:1 row using `base', nogenerate
tempname P
postfile `P' double(b s) using "`c(tmpdir)'/ch02_boot_est.dta", replace
forvalues r = 1/1000 {
    preserve
    quietly drop if c`r' == 0
    quietly expand c`r'
    quietly logit net income health temperature
    quietly predict double psb, pr
    quietly gen double wb = cond(net, 1/psb, 1/(1 - psb))
    quietly regress malaria_risk net [aweight = wb]
    post `P' (_b[net]) (_se[net])
    restore
}
postclose `P'
use "`c(tmpdir)'/ch02_boot_est.dta", clear
gen double z = (b - `theta')/s
q7 z, p(0.975)
local up = r(q)
q7 z, p(0.025)
local dn = r(q)
quietly summarize b
local bmean = r(mean)
local lower = `theta' - `up'*`se'
local upper = `theta' - `dn'*`se'
pnum ex2_5 lower `lower' estimate `bmean' upper `upper'

* tipping points and the adjustment for a binary confounder
pnum ex2_6 d1 `upper'/1 d2 `upper'/2 d3 `upper'/3 d4 `upper'/4 d5 `upper'/5
local shift = (0.26 - 0.05)*(-10)
pnum ex2_7 estimate `bmean'-`shift' lower `lower'-`shift' upper `upper'-`shift'

parity_close
