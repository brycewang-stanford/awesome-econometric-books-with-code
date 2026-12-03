* de Chaisemartin and D'Haultfoeuille, Chapter 9 with Pierce and Schott (2016):
* US manufacturing employment after permanent normal trade relations with
* China (2001), a heterogeneous adoption design: every industry is exposed,
* with an intensity (the NTR gap) that is close to zero for some.
* The authors' Solutions/Pierce and Schott 2016/solution.do, with every number
* exported.
clear all
do dd_setup.do
parity_open ch09

use "$dd/pierce_schott_didtextbook.dta", clear

*1) TWFE regressions (first differences from 2000; HC2 with the Bell-McCaffrey
*   degrees of freedom: one industry per cluster)
foreach y in 2001 2002 2004 2005 {
    reg delta`y' ntrgap, vce(hc2 indusid, dfadjust)
    pex ex9_1_fd_`y'
    matrix T = r(table)
    pnum ex9_1_fd_`y'_test p T[4,1]
}

*2) Weights analysis
twowayfeweights delta2001 indusid cons ntrgap ntrgap, type(fdTR)
ptwfw ex9_2_weights

*3) Test that the NTR-gap treatment is as good as randomly assigned
reg ntrgap lemp1997 lemp1998 lemp1999 lemp2000, vce(hc2 indusid, dfadjust)
pex ex9_3_balance
test lemp1997 lemp1998 lemp1999 lemp2000
pnum ex9_3_test F r(F) p r(p)

*4) DID-RD estimator
preserve
reshape long lemp, i(indusid) j(year)
replace ntrgap=0 if year<=2000
did_had lemp indusid year ntrgap, effects(4) placebo(3) graph_off
pbv ex9_4_had e(b) e(V)
matrix E = e(estimates)
* bias-corrected confidence intervals (rows: Placebo_1-3, then Effect_1-4)
forvalues i = 1/7 {
    pnum ex9_4_had_ci lb`i' E[`i',3] ub`i' E[`i',4]
}
* optimal bandwidth, units inside it, and the quasi-untreated-group test
pnum ex9_4_had_bw bw E[4,6] n_bw E[4,7] qug_T E[4,8] qug_p E[4,9]
restore

parity_close
