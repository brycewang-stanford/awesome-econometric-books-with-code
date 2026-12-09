* Chapter 8 -- Higher-level models with nested random effects
* Reference run for ch08_three_level.py; after the book's ch8.do.
* dfmethod(kroger): its degrees of freedom are exported separately.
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
mixed w || id: || method:, reml dfmethod(kroger)
matrix D = e(df)
pnum sec8_6_kroger df el(D,1,1) p 2*ttail(el(D,1,1),abs(_b[_cons]/_se[_cons]))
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
mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || schoolid: || id:, reml dfmethod(kroger)
matrix D = e(df)
* e(df) follows e(b): 1b.treatment 2.treatment 3.treatment 4b.treatment relyear
* 1.t#c.relyear 2.t#c.relyear 3.t#c.relyear 4b.t#c.relyear age_at_time0 0b.boy 1.boy _cons
matrix list D
foreach p in t1:1 t2:2 t3:3 relyear:5 t1_yr:6 t2_yr:7 t3_yr:8 age_at_time0:10 boy:12 _cons:13 {
    gettoken v c : p, parse(":")
    local c = substr("`c'", 2, .)
    file write pfile "sec8_12_kroger,df_`v'," %21.0g (el(D,1,`c')) ",0" _n
}

* 8.13 Three-level random-coefficient models
mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || schoolid: || id: relyear, covariance(unstructured) reml
matrix list e(b)
pex sec8_13_rc
pnum sec8_13_rc_vc v3 exp(2*_b[lns1_1_1:_cons]) v_slope exp(2*_b[lns2_1_1:_cons]) v_cons exp(2*_b[lns2_1_2:_cons]) cov tanh(_b[atr2_1_1_2:_cons])*exp(_b[lns2_1_1:_cons]+_b[lns2_1_2:_cons]) ve exp(2*_b[lnsig_e:_cons])
pnum sec8_13_rc_ll ll e(ll)
estimates store mod2
lrtest mod1 mod2
pnum sec8_13_lrtest chi2 r(chi2)
mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || schoolid: relyear, covariance(unstructured) || id: relyear, covariance(unstructured) reml
pex sec8_13_rc2
pnum sec8_13_rc2_ll ll e(ll)

parity_close
