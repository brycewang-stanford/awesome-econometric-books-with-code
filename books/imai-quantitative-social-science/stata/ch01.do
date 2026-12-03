* Imai, Quantitative Social Science, Chapter 1 -- introduction (ch01.do).
clear all
do qss_setup.do
parity_open ch01

pnum sec1_3_arith add 5+3 sub 5-3 div 5/3 pow 5^3 mul 5*(10-3) sqrt sqrt(4)

clear
input double world_pop
2525779
3026003
3691173
4449049
5320817
6127700
6916183
end
forvalues j = 1/7 {
    pnum sec1_3_million m`j' world_pop[`j']/1000
}
forvalues j = 1/7 {
    pnum sec1_3_rate r`j' world_pop[`j']/world_pop[1]
}
forvalues j = 1/6 {
    pnum sec1_3_increase pct`j' (world_pop[`j'+1]-world_pop[`j'])/world_pop[`j']*100
}
summarize world_pop
pnum sec1_3_functions length r(N) min r(min) max r(max) mean r(mean) sum r(sum)
clear
set obs 10
gen double z = _n
summarize z
pnum sec1_3_my_summary sum r(sum) length r(N) mean r(mean)

import delimited using "$qss/INTRO/UNpop.csv", varnames(1) asdouble clear
rename worldpop world_pop
psumr sec1_3_unpop year world_pop
forvalues j = 1(2)7 {
    local k = (`j' + 1)/2
    pnum sec1_3_every_other y`k' world_pop[`j']
}
set obs 8
summarize world_pop
pnum sec1_3_mean_narm mean r(mean)

parity_close
