* Gerber and Green, Field Experiments, Chapter 5 (ch05.do).
clear all
do gg_setup.do
parity_open ch05

use "$data/Gerber_Green_APSRsubset_2005.dta", clear
keep if onetreat == 1 & mailings == 0 & phongotv == 0 & persons == 1
regress v98 persngrp
pex ex5_1_itt
regress v98 persngrp, vce(hc3)
pex ex5_1_itt_hc3
regress cntany persngrp
pex ex5_2_itt_d
regress cntany persngrp, vce(hc3)
* every control has cntany = 0, so the constant's HC3 variance is 0 up to
* rounding (Stata: missing, from a variance of -0): export the slope only
pbse ex5_2_itt_d_hc3 persngrp _b[persngrp] _se[persngrp]
file write pfile "ex5_2_itt_d_hc3,_N," %21.0g (e(N)) "," _n
ivregress 2sls v98 (cntany = persngrp), small
pex ex5_3_cace
ivregress 2sls v98 (cntany = persngrp), small vce(robust)
pex ex5_3_cace_robust

parity_close
