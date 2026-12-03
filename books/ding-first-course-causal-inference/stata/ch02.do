* Ding, Chapter 2 -- Stata reference run (reads the draws of ch02_potential_outcomes.py).
clear all
do dn_setup.do
parity_open ch02
mata: D = dn_draws("ch02", 2, 500)'
clear
set obs 500
getmata (y0 zr) = D
generate double tau = -0.5 + y0
generate double y1 = y0 + tau
generate double z = tau >= 0
generate double y = z*y1 + (1 - z)*y0
regress y z
pex sec2_3_perfect
replace z = zr
replace y = z*y1 + (1 - z)*y0
regress y z
pex sec2_3_random
parity_close
