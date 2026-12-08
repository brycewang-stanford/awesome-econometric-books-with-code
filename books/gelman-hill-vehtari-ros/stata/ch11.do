* Regression and Other Stories, Chapter 11 -- Stata reference run.
do ros_setup.do
parity_open ch11
rosuse introclass
regress final midterm
pex sec11_1_introclass
rosuse newcomb
regress y
pex sec11_2_newcomb
rosuse unemp
tsset year
regress y L.y
pex sec11_3_unemp_ar1
rosuse kidiq
regress kid_score mom_hs mom_iq
pnum sec11_4_kid_r2 r2 e(r2) r2_adj e(r2_a)
parity_close
