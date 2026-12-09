* Chapter 7 -- Growth-curve models (Asian children)
* Reference run for ch07_growth_curves.py; after the book's ch7.do.
* The book uses vce(robust): each model is run with and without it.
do rh_setup
parity_open ch07
use "$ml/asian", clear
generate girl = gender==2
generate age2 = age^2

* 7.3.1 Polynomial models
mixed weight girl age age2 || id: age, covariance(unstructured) mle
pex sec7_3_quad
pvc sec7_3_quad_vc
pnum sec7_3_quad_ll ll e(ll)
estimates store rc
mixed weight girl age age2 || id: age, covariance(unstructured) mle vce(robust)
pex sec7_3_quad_robust
mixed weight girl age age2 || id: age age2, covariance(unstructured) mle
pex sec7_3_quad_rc2
pnum sec7_3_quad_rc2_ll ll e(ll)
mixed weight girl age age2 || id: age age2, covariance(unstructured) mle vce(robust)
pex sec7_3_quad_rc2_robust

* 7.3.2 Piecewise linear models
mkspline ages1 .4 ages2 .9 ages3 1.5 ages4 = age
mixed weight girl ages1 ages2 ages3 ages4 || id: age, covariance(unstructured) mle
pex sec7_3_spline
pvc sec7_3_spline_vc
mixed weight girl ages1 ages2 ages3 ages4 || id: age, covariance(unstructured) mle vce(robust)
pex sec7_3_spline_robust

* 7.4 Cross-level interaction
generate girl_age = girl*age
mixed weight girl age girl_age age2 || id: age, covariance(unstructured) mle
pex sec7_4_inter
pvc sec7_4_inter_vc
mixed weight girl age girl_age age2 || id: age, covariance(unstructured) mle vce(robust)
pex sec7_4_inter_robust

* 7.5.1 Heteroskedasticity at level 1
mixed weight girl age age2 || id: age, covariance(unstructured) mle residuals(independent, by(gender))
pex sec7_5_het
pnum sec7_5_het_vc v1 exp(2*_b[lnsig_e:_cons]) v2 exp(2*(_b[lnsig_e:_cons]+_b[r_lns2ose:_cons])) ll e(ll)
lrtest rc ., force
pnum sec7_5_het_lrtest chi2 r(chi2) df r(df)

parity_close
