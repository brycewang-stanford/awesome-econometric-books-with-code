* Train, Discrete Choice Methods with Simulation, Chapter 10 (ch10.do):
* mixed logit by maximum simulated likelihood on Train's vehicle data
* (mxlmsl.m). SSC mixlogit (Hole): ssc install mixlogit. ln(3) makes the
* last three variables of rand() lognormal, exp(b + s z), as Train's
* distribution 2. The draws are mixlogit's Halton draws (nrep(100)
* burn(15)), not Train's 100 MLHS draws.
clear all
do dcm_setup.do
parity_open ch10

import delimited using "$csv/vehicle.csv", clear asdouble
* as in mxlmsl.m: minus price in tens of thousands of dollars, minus operating cost
replace neg_price = -neg_price/10000
replace neg_opcost = -neg_opcost
sort person situation

local spec chosen high_perf med_hi_perf, rand(electric hybrid neg_price neg_opcost range) ln(3) group(situation) id(person) nrep(100) burn(15)
* With a fixed set of draws, b + s z and b - s z give different simulated
* likelihoods. From its default start, mixlogit ends with a negative SD of
* electric at log likelihood -1306.6117; sp.mixlogit keeps every SD positive.
* Restarting mixlogit from its own estimates with the SDs made positive
* reaches the higher maximum on that branch.
mixlogit `spec'
display "log likelihood from the default start: " %12.4f e(ll)
matrix b0 = e(b)
local k = colsof(b0)
forvalues j = 8/`k' {
    matrix b0[1,`j'] = abs(b0[1,`j'])
}
mixlogit `spec' from(b0, copy)
psd ex10_1 high_perf med_hi_perf electric hybrid neg_price neg_opcost range
psc ex10_1_ll e(ll)

parity_close
