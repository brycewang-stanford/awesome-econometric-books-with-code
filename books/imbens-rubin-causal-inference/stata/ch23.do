* Imbens and Rubin, chapters 23-25 -- Stata reference run for ch23_25_noncompliance.py
clear all
do ir_setup.do
parity_open ch23

import delimited using "$ird/flu.csv", clear asdouble varnames(1)
describe, simple
rename treatmentassigned Z
rename treatmentreceived W
rename outcome Y
rename heartdisease heart
keep if female == 1
replace age = (age - 65) / 10

ttest W, by(Z) unequal
pest ex23_1_itt_w (r(mu_2)-r(mu_1)) r(se)
ttest Y, by(Z) unequal
pest ex23_2_itt_y (r(mu_2)-r(mu_1)) r(se)

ivregress 2sls Y (W = Z), vce(robust)
pex ex23_3_late
ivregress 2sls Y (W = Z) age copd heart, vce(robust)
pex ex23_4_late_cov

quietly summarize W if Z == 0
local at = r(mean)
quietly summarize W if Z == 1
local nt = 1 - r(mean)
pnum ex24_1_shares complier (1-`at'-`nt') always `at' never `nt'

parity_close
