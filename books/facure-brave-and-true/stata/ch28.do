* Facure, Appendix -- When Prediction Fails (ch28.do).
* Reads the simulated customers written by ch28_when_prediction_fails.py.
clear all
do fb_setup.do
parity_open ch28

fbcsv ch28_customers.csv sim
levelsof coupons, local(cs)
local out
foreach c of local cs {
    quietly count if coupons == `c'
    local out `out' n`c' `r(N)'
}
pnum ex28_1 `out'

quietly correlate customer_id region income age net_value coupons
matrix C = r(C)
local out
local i 0
foreach v in customer_id region income age net_value {
    local ++i
    local out `out' `v' `=C[`i', 6]'
}
pnum ex28_2 `out'

foreach c of local cs {
    quietly mean net_value if coupons == `c'
    file write pfile "ex28_3,c`c'," %21.0g (_b[net_value]) "," %21.0g (_se[net_value]) _n
}

fbcsv ch28_simple_policy.csv sim
quietly summarize net_value
pnum ex28_4 simple_policy_gain r(mean)

parity_close
