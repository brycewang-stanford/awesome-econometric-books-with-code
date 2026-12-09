* Colonescu, Principles of Econometrics with R, Chapter 9 (ch09.do).
clear all
do rp_setup.do
parity_open ch09

use "$rp/okun.dta", clear
gen t = _n
tsset t
regress D.u L(0/3).g
pex sec9_2_L3
local r2_3 = e(r2)
local F_3 = e(F)
estat ic
matrix S = r(S)
local a3 = S[1,5]
local b3 = S[1,6]
regress D.u L(0/2).g
pex sec9_2_L2
local r2_2 = e(r2)
local F_2 = e(F)
estat ic
matrix S = r(S)
pnum sec9_2_fit r2_L3 `r2_3' F_L3 `F_3' aic_L3 `a3' bic_L3 `b3' r2_L2 `r2_2' F_L2 `F_2' aic_L2 S[1,5] bic_L2 S[1,6]
corrgram g, lags(12)
matrix A = r(AC)
local args
forvalues j = 1/12 {
    local args `args' ac`j' A[1,`j']
}
pnum sec9_2_acf `args'

regress g L.g L2.g
pex sec9_7_ar2
predict eh, resid
quietly summarize eh
local vp = r(Var)*(r(N)-1)/r(N)
local c = _b[_cons]
local a1 = _b[L.g]
local a2 = _b[L2.g]
local f1 = `c' + `a1'*g[98] + `a2'*g[97]
local f2 = `c' + `a1'*`f1' + `a2'*g[98]
local f3 = `c' + `a1'*`f2' + `a2'*`f1'
local p2 = `a1'*`a1' + `a2'
local s1 = sqrt(`vp')
local s2 = sqrt(`vp'*(1 + `a1'^2))
local s3 = sqrt(`vp'*(1 + `a1'^2 + `p2'^2))
pnum sec9_8_fcst f1 `f1' f2 `f2' f3 `f3' se1 `s1' se2 `s2' se3 `s3' lo95_1 `f1'-invnormal(0.975)*`s1' hi95_1 `f1'+invnormal(0.975)*`s1'
local args
forvalues i = 1/5 {
    quietly regress g L(1/`i').g
    quietly estat ic
    matrix S = r(S)
    local args `args' aic`i' `=S[1,5]' bic`i' `=S[1,6]'
}
pnum sec9_7_ic `args'

use "$rp/phillips_aus.dta", clear
gen t = _n
tsset t
gen du = D.u
regress inf du
pex sec9_3
predict ehat, resid
corrgram ehat, lags(5)
matrix A = r(AC)
pnum sec9_3_acf ac1 A[1,1] ac2 A[1,2] ac3 A[1,3] ac4 A[1,4] ac5 A[1,5]
estat dwatson
psc sec9_3_dw r(dw)
estat bgodfrey, lags(4)
psc sec9_3_bg_chi4_fill0 el(r(chi2),1,1)
estat bgodfrey, lags(4) nomiss0
psc sec9_3_bg_chi4_fillna el(r(chi2),1,1)
* lmtest::bgtest(type="F"): Wald F of the lagged residuals in the auxiliary regression
gen le0 = cond(missing(L.ehat), 0, L.ehat) if !missing(ehat)
quietly regress ehat du le0
test le0
psc sec9_3_bg_f1_fill0 r(F)
quietly regress ehat du L.ehat
test L.ehat
psc sec9_3_bg_f1_fillna r(F)

regress inf du
rphac sec9_4_vcovhac, kernel(qs) bw(andrews) adjust
rphac sec9_4_neweywest, kernel(bartlett) bw(nw) prewhite
rphac sec9_4_kernhac, kernel(qs) bw(andrews) prewhite adjust

gen linf = L.inf
gen ldu = L.du
nl (inf = {b1}*(1-{r1}) + {b2}*du + {r1}*linf - {r1}*{b2}*ldu) if !missing(ldu), initial(r1 0.5 b1 0.5 b2 -0.5)
pall sec9_4_nls
regress inf L.inf du L.du
pex sec9_4_gen
testnl _b[L.du] = -_b[L.inf]*_b[du]
psc sec9_4_nlwald r(chi2)

* 9.8: HoltWinters(g, beta=FALSE, gamma=FALSE), simple exponential smoothing
* with alpha by least squares, the level starting at the first observation
use "$rp/okun.dta", clear
gen t = _n
tsset t
tssmooth exponential double sm = g, s0(`=g[1]') forecast(1)
pnum sec9_8_hw a r(alpha) sse r(rss) fc1 sm[_N]

parity_close
