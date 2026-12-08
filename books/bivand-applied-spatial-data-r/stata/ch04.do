* Bivand, Pebesma and Gomez-Rubio, Chapter 4 -- the SMR of lip cancer in the
* 56 Scottish districts and its Poisson probability map (ch04.do). Reads
* scotland.csv, which ch04_import_export.py writes to $asdar.
clear all
do asdar_setup.do
parity_open ch04

import delimited using "$asdar/scotland.csv", clear asdouble case(preserve)

* probmap(O, E): relRisk / 100 = O / E and pmap = ppois(O, E) (die.R:319-322)
generate double smr = Observed / Expected
generate double pmap = poisson(Expected, Observed)
generate double smr2 = smr^2
summarize smr
local m = r(mean)
local lo = r(min)
local hi = r(max)
summarize smr2
pnum ex4_1_smr mean `m' min `lo' max `hi' sumsq r(sum) smr1 smr[1] smr2 smr[2] smr3 smr[3]
count if pmap < 0.05
local nlo = r(N)
count if pmap > 0.95
local nhi = r(N)
summarize pmap
pnum ex4_1_pmap sum r(sum) min r(min) max r(max) n_lt05 `nlo' n_gt95 `nhi' p1 pmap[1] p2 pmap[2] p3 pmap[3]

parity_close
