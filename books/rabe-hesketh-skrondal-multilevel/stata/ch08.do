* Chapter 8 -- Higher-level models with nested random effects
* Reference run for ch08_three_level.py; after the book's ch8.do.
* dfmethod(kroger) is left out: StatsPAI has no Kenward-Roger method.
do rh_setup
parity_open ch08
use "$ml/pefr", clear
reshape long wm wp, i(id) j(occasion)
generate i = _n
reshape long w, i(i) j(meth) string
encode meth, generate(method)
recode method 2=0

* 8.6 Three-level variance-components model
mixed w || id: || method:, reml
pex sec8_6_three
pvc3 sec8_6_three_vc
pnum sec8_6_three_ll ll e(ll)
estat icc
pnum sec8_6_icc id r(icc3) id_method r(icc2)
estimates store thrlev
* 8.8 Testing variance components
quietly mixed w || id:, reml
lrtest thrlev .
pnum sec8_8_lrtest chi2 r(chi2)
* 8.9 Method as a fixed effect
mixed w method || id: || method:, reml
pex sec8_9_method
pvc3 sec8_9_method_vc

* 8.12 Three-level random-intercept model: Kenyan children
use "$ml/kenya", clear
mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || schoolid: || id:, reml
pex sec8_12_ri
pvc3 sec8_12_ri_vc
pnum sec8_12_ri_ll ll e(ll)
estimates store mod1
* 8.13 Random coefficients in a three-level model: not compared (sp.mixed
* fits three-level models with random intercepts only)

parity_close
