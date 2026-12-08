* Gerber and Green, Field Experiments, Chapter 8 (ch08.do).
* Run ../ch08_interference.py first: it writes the simulated units.
clear all
do gg_setup.do
parity_open ch08

import delimited using "$sim/ch08_units.csv", clear asdouble
gen double d01 = y01 - y00
gen double d10 = y10 - y00
gen double d11 = y11 - y00
foreach v in d01 d10 d11 {
    quietly summarize `v' if numnear > 0
    local `v' = r(mean)
}
preserve
import delimited using "$sim/ch08_nonexp.csv", clear asdouble
gen double d = y10 - y00
quietly summarize d if numnear > 0
local dn = r(mean)
restore
pnum ex8_2_true t01 `d01' t10 `d10' t11 `d11' t10_non `dn'
regress y i.cond
pex ex8_3_naive
regress y i.cond [aw=weight] if numnear > 0
pex ex8_3_ipw
regress y i.cond [aw=weight] if numnear == 0
pex ex8_3_ipw_isolated
* exact exposure probabilities under complete randomization (10 of 30 treated):
* P(no treated neighbour | own z) = comb(29 - d, 10 - z) / comb(29, 10 - z)
gen byte own = mod(cond, 10)
gen double pnone = comb(29 - numnear, 10 - own) / comb(29, 10 - own)
gen double pown = cond(own == 1, 10 / 30, 20 / 30)
gen double pexact = pown * cond(cond >= 10, 1 - pnone, pnone)
regress y i.cond [aw=1/pexact] if numnear > 0
local t01 = _b[1.cond]
local t10 = _b[10.cond]
local t11 = _b[11.cond]
foreach c in 0 1 10 11 {
    quietly summarize y [aw=1/pexact] if numnear > 0 & cond == `c'
    local m`c' = r(mean)
}
pnum ex8_3_exact mean00 `m0' mean01 `m1' mean10 `m10' mean11 `m11' t01 `t01' t10 `t10' t11 `t11'
import delimited using "$sim/ch08_nonexp.csv", clear asdouble
regress y exposed [aw=weight] if numnear > 0
pex ex8_3_nonexp

parity_close
