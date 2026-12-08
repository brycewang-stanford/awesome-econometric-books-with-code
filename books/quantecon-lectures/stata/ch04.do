* QuantEcon, "Maximum Likelihood Estimation": Treisman (2016) (ch04.do).
clear all
do qel_setup.do
parity_open ch04

* 4.1 Poisson regression on the lecture's five observations
input double(y x1 x2)
1 2 5
0 1 3
1 4 2
1 5 2
0 3 1
end
poisson y x1 x2
pex sec4_1

* 4.2 Billionaires in 2008, HC0 s.e.: Stata's vce(robust) times sqrt((N-1)/N)
use "$qel/fp.dta", clear
keep if year == 2008
local reg1 lngdppc lnpop gattwto08
local reg2 `reg1' lnmcap08 rintr topint08
local reg3 `reg2' nrrents roflaw
forvalues m = 1/3 {
    poisson numbil0 `reg`m'', vce(robust)
    local N = e(N)
    local f = sqrt((`N' - 1) / `N')
    local args
    foreach v in `reg`m'' _cons {
        local args `args' `v' _b[`v'] _se[`v']*`f'
    }
    pse sec4_2_m`m' `args'
    file write pfile "sec4_2_m`m',_N," %21.0g (`N') "," _n
    scalar ll`m' = e(ll)
    scalar r2p`m' = e(r2_p)
    if `m' == 3 {
        predict double prediction, n
        gen double difference = numbil0 - prediction if e(sample)
        quietly summarize prediction if e(sample)
        scalar mpred = r(mean)
    }
}
pnum sec4_2_fit ll1 ll1 ll2 ll2 ll3 ll3 r2p1 r2p1 r2p2 r2p2 r2p3 r2p3

* 4.3 The five largest excesses over the model-3 prediction
gsort -difference
pnum sec4_3 diff1 difference[1] diff2 difference[2] diff3 difference[3] diff4 difference[4] diff5 difference[5] mean_pred mpred

* 4.4 Probit on the exercise's five observations
clear
input double(y x1 x2)
1 2 4
0 1 1
1 4 3
1 5 6
0 3 5
end
probit y x1 x2
pex sec4_4

parity_close
