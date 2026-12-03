* Ruppert & Matteson, SDAFE 2e, Chapter 4 (ch04.do).
clear all
do sd_setup.do
parity_open ch04

import delimited using "$csv/EuStockMarkets.csv", clear asdouble case(preserve)
local out
foreach k in DAX SMI CAC FTSE {
    gen double l`k' = ln(`k') - ln(`k'[_n-1])
    quietly swilk l`k'
    local out `out' W_`k' `=r(W)' p_`k' `=r(p)'
}
pnum ex4_1_swilk `out'

import delimited using "$csv/ford.csv", clear asdouble case(preserve)
quietly summarize FORD, detail
local m = r(mean)
local md = r(p50)
local sd = r(sd)
quietly swilk FORD
pnum ex4_2_ford mean `m' median `md' sd `sd' W r(W) p r(p)

parity_close
