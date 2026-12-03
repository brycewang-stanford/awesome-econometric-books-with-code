clear
set more off
capture log close
log using coint-4, replace
/*
	Spurious regression
*/
clear
set obs 2000
set seed 47
generate e1 = rnormal()
generate rw1 = e1 in f
replace rw1 = rw1[_n-1] + e1 in 2/l
set seed 23
generate e2 = rnormal()
generate rw2 = e2 in f
replace rw2 = rw2[_n-1] + e2 in 2/l
regress rw1 rw2
log close
