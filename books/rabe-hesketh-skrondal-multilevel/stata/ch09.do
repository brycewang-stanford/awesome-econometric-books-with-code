* Chapter 9 -- Crossed random effects
* Reference run for ch09_crossed.py; after the book's ch9.do.
* dfmethod(kroger): e(V) is unadjusted; the Kenward-Roger standard errors
* (e(V_df)) and degrees of freedom are exported separately.
do rh_setup
parity_open ch09

* 9.3 Grunfeld: firms crossed with years
use "$ml/grunfeld", clear
* (5000 EM iterations before the Newton steps: at its default mixed stops short of
* the maximum on this flat likelihood)
mixed I F C || _all: R.fn || yr:, reml dfmethod(kroger) emiterate(5000) emtolerance(1e-15)
pex sec9_3_crossed
pnum sec9_3_crossed_vc v_fn exp(2*_b[lns1_1_1:_cons]) v_yr exp(2*_b[lns2_1_1:_cons]) ve exp(2*_b[lnsig_e:_cons]) ll e(ll)
matrix D = e(df)
matrix VD = e(V_df)
pnum sec9_3_kroger df_F el(D,1,1) df_C el(D,1,2) df__cons el(D,1,3) se_F sqrt(el(VD,1,1)) se_C sqrt(el(VD,2,2)) se__cons sqrt(el(VD,3,3))
estat sd, variance post coeflegend
pnum sec9_3_icc fn _b[_all:var(R_fn)]/(_b[_all:var(R_fn)]+_b[yr:var(_cons)]+_b[Residual:var(e)])

* 9.6 Fife: primary schools crossed with secondary schools
use "$ml/fife", clear
mixed attain || _all: R.sid || pid:, reml
estimates store additive
pex sec9_6_additive
pnum sec9_6_additive_vc v_sid exp(2*_b[lns1_1_1:_cons]) v_pid exp(2*_b[lns2_1_1:_cons]) ve exp(2*_b[lnsig_e:_cons]) ll e(ll)
estat sd, variance post coeflegend
local t _b[_all:var(R_sid)]+_b[pid:var(_cons)]+_b[Residual:var(e)]
pnum sec9_6_icc sid _b[_all:var(R_sid)]/(`t') pid _b[pid:var(_cons)]/(`t') both (_b[_all:var(R_sid)]+_b[pid:var(_cons)])/(`t')

* 9.7 Random interaction
* (EM iterations first, as in 9.3)
mixed attain || _all: R.sid || pid: || sid:, reml emiterate(5000) emtolerance(1e-15)
estimates store interaction
pex sec9_7_interaction
pnum sec9_7_interaction_vc v_sid exp(2*_b[lns1_1_1:_cons]) v_pid exp(2*_b[lns2_1_1:_cons]) v_comb exp(2*_b[lns3_1_1:_cons]) ve exp(2*_b[lnsig_e:_cons]) ll e(ll)
lrtest additive interaction
pnum sec9_7_lrtest chi2 r(chi2) df r(df)
quietly mixed attain || sid:, reml
estimates store secondary
lrtest secondary additive
pnum sec9_7_lrtest_secondary chi2 r(chi2) df r(df)

parity_close
