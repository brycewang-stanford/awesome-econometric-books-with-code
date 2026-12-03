* Brooks, Chapter 4 -- hedging revisited (ch04.do)
clear all
do bf_setup.do
parity_open ch04
use "$bf/SandPhedge.dta", clear
regress spot futures
test futures = 1
psc sec4_1_levels_F r(F)
gen double ret_spot = 100*ln(spot/spot[_n-1])
gen double ret_future = 100*ln(futures/futures[_n-1])
regress ret_spot ret_future
test ret_future = 1
psc sec4_2_returns_F r(F)
parity_close
