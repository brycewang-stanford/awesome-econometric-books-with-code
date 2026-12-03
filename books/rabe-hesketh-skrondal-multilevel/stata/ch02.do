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

* 2.9 Crossed versus nested effects: occasion as a fixed effect
generate occ2 = occasion==2
mixed wm occ2 || id:, reml
pex sec2_9_occ2
pvc sec2_9_occ2_vc
xtreg wm occ2, re
pex sec2_9_occ2_re
* the book's xttest0 follows xtreg wm, re (no regressor), which sp.panel cannot fit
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
