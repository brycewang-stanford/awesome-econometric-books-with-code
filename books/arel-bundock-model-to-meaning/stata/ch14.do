* Arel-Bundock, Model to Meaning (2026), Chapter 14 -- Stata reference run.
* Delta method (simulated data drawn by m2m_data.py) and the HC0 sandwich.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch14

* 14.1 delta method
m2muse delta_sim
regress Y X Z
pex sec14_1_lm
local b2 = _b[X]
local v = _se[X]^2
pnum sec14_1_1_byhand b2 `b2' v `v' logb2 ln(`b2') se_log sqrt(`v'/(`b2')^2)
nlcom log(_b[X])
prow sec14_1_1_log r1 r(b)[1,1] sqrt(r(V)[1,1])
lincom X - Z
pnum sec14_1_2_byhand diff r(estimate) se r(se)
prow sec14_1_2_diff r1 r(estimate) r(se)

* 14.1.3 classical and HC0 standard errors of the difference in means
m2muse thornton
drop if missing(incentive) | missing(outcome)
regress outcome incentive
pex sec14_1_3_ols
predict double e, residuals
mata:
    X = st_data(., "incentive"), J(st_nobs(), 1, 1)
    e = st_data(., "e")
    B = invsym(cross(X, X))
    V0 = B * cross(X, e:^2, X) * B
    st_matrix("V0", V0)
end
prow sec14_1_3_hc0 incentive _b[incentive] sqrt(V0[1,1])
prow sec14_1_3_hc0 _cons _b[_cons] sqrt(V0[2,2])
prow sec14_1_3_hc0_ame r1 _b[incentive] sqrt(V0[1,1])

parity_close
