* Chapter 7 -- Growth-curve models (Asian children)
* Reference run for ch07_growth_curves.py; after the book's ch7.do.
* The book uses vce(robust); sp.mixed has none, so standard errors are model-based.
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
mixed weight girl age age2 || id: age age2, covariance(unstructured) mle
pex sec7_3_quad_rc2
pnum sec7_3_quad_rc2_ll ll e(ll)

* 7.3.2 Piecewise linear models
mkspline ages1 .4 ages2 .9 ages3 1.5 ages4 = age
mixed weight girl ages1 ages2 ages3 ages4 || id: age, covariance(unstructured) mle
pex sec7_3_spline
pvc sec7_3_spline_vc

* 7.4 Cross-level interaction
generate girl_age = girl*age
mixed weight girl age girl_age age2 || id: age, covariance(unstructured) mle
pex sec7_4_inter
pvc sec7_4_inter_vc

parity_close
