* Brooks, Chapter 3 -- the optimal hedge ratio (ch03.do)
clear all
do bf_setup.do
parity_open ch03
use "$bf/SandPhedge.dta", clear
regress spot futures
pex sec3_1_levels
gen double ret_spot = 100*ln(spot/spot[_n-1])
gen double ret_future = 100*ln(futures/futures[_n-1])
regress ret_spot ret_future
pex sec3_2_returns
parity_close
