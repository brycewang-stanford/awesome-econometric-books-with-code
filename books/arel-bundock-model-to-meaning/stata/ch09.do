* Arel-Bundock, Model to Meaning (2026), Chapter 9 -- Stata reference run.
* Regression adjustment with HC2 standard errors; a 2x2 factorial design.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch09

m2muse thornton
regress outcome i.incentive, vce(hc2)
pex sec9_1_dim
margins, dydx(incentive)
prow sec9_1_dim_ame r1 r(b)[1,2] sqrt(r(V)[2,2])
regress outcome i.incentive##c.(age distance hiv2004), vce(hc2)
pex sec9_1_lin
margins, dydx(incentive)
prow sec9_1_lin_ame r1 r(b)[1,2] sqrt(r(V)[2,2])

m2muse factorial_01
regress Y i.Ta##i.Tb
pex sec9_2_lm
estimates store m
margins, over(Ta Tb) post
pex sec9_2_cells
estimates restore m
margins if Tb == 0, dydx(Ta)
prow sec9_2_ta_tb0 r1 r(b)[1,2] sqrt(r(V)[2,2])
margins, at(Ta = 0 Tb = 0) at(Ta = 1 Tb = 1) post
lincom _b[2._at] - _b[1._at]
prow sec9_2_cross r1 r(estimate) r(se)
estimates restore m
margins, dydx(Ta) over(Tb) post
pex sec9_2_by_tb, eq(1.Ta)
lincom _b[1.Ta:1.Tb] - _b[1.Ta:0.Tb]
prow sec9_2_interaction r1 r(estimate) r(se)

parity_close
