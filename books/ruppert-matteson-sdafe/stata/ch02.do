* Ruppert & Matteson, SDAFE 2e, Chapter 2 (ch02.do).
clear all
do sd_setup.do
parity_open ch02

import delimited using "$csv/Stock_Bond.csv", clear asdouble case(preserve)
foreach k in GM F MSFT MRK {
    gen double r`k' = `k'_AC/`k'_AC[_n-1] - 1
}
quietly correlate rGM rF
local a = r(rho)
quietly correlate rMSFT rMRK
pnum ex2_1_cor gm_f `a' msft_mrk r(rho)

parity_close
