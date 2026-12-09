* Chapter 2 -- Variance-components models (peak expiratory flow)
* Reference run for ch02_variance_components.py; after the book's ch2.do.
do rh_setup
parity_open ch02
use "$ml/pefr", clear
reshape long wp wm, i(id) j(occasion)
xtset id

* 2.5.2 Using xtreg
xtreg wm, mle
pex sec2_5_xtreg_mle
* 2.5.3 Using mixed
mixed wm || id:, mle
pex sec2_5_mixed_ml
pvc sec2_5_mixed_ml_vc
pnum sec2_5_mixed_ml_ll ll e(ll)
mixed wm || id:, reml
pex sec2_5_mixed_reml
pvc sec2_5_mixed_reml_vc
pnum sec2_5_mixed_reml_ll ll e(ll)
estat icc
pnum sec2_5_icc icc r(icc2) se r(se2)

* 2.6 Hypothesis tests
mixed wm || id:, reml dfmethod(kroger)
matrix D = e(df)
pnum sec2_6_kroger df el(D,1,1) p 2*ttail(el(D,1,1),abs(_b[_cons]/_se[_cons]))
quietly mixed wm || id:, reml
pnum sec2_6_lrtest chi2 e(chi2_c) p e(p_c)
estimates store ri
quietly mixed wm, reml
lrtest ri .
pnum sec2_6_lrtest_chi2 chi2 r(chi2) df r(df) p r(p)
xtreg wm, re
pex sec2_6_xtreg_re
xttest0
pnum sec2_6_xttest0 lm r(lm) df r(df) p r(p)
xtreg wm, fe
pnum sec2_6_xtreg_fe cons _b[_cons] se _se[_cons] sigma_u e(sigma_u) F e(F_f) df1 e(df_a) df2 e(df_r)

* 2.9 Crossed versus nested effects: occasion as a fixed effect
generate occ2 = occasion==2
mixed wm occ2 || id:, reml
pex sec2_9_occ2
pvc sec2_9_occ2_vc
xtreg wm occ2, re
pex sec2_9_occ2_re
* xttest0 after the model with occ2 (the book's, without occ2, is in 2.6)
xttest0
pnum sec2_9_xttest0 lm r(lm) df r(df) p r(p)
xtreg wm occ2, fe
pex sec2_9_occ2_fe

* 2.10.3 Inference for beta
regress wm
pex sec2_10_ols
regress wm, vce(cluster id)
pex sec2_10_cluster

parity_close
