* Ruppert & Matteson, SDAFE 2e, Chapter 19 (ch19.do).
clear all
do sd_setup.do
parity_open ch19

import delimited using "$csv/SP500.csv", clear asdouble case(preserve)
keep in 1784/2783
gen t = _n
tsset t
* R's quantile type 7: x[floor(h)] + (h - floor(h)) (x[floor(h)+1] - x[floor(h)]), h = (n - 1) alpha + 1
preserve
sort r500
local h = (_N-1)*.05 + 1
local lo = floor(`h')
scalar q = r500[`lo'] + (`h'-`lo')*(r500[`lo'+1] - r500[`lo'])
restore
quietly count if r500 < scalar(q)
local nb = r(N)
quietly summarize r500 if r500 < scalar(q)
local es = -20000*r(sum)/`nb'
quietly summarize r500
pnum ex19_1_var q scalar(q) VaR_nonp -20000*scalar(q) n_below `nb' ES_nonp `es' VaR_norm -20000*(r(mean)+r(sd)*invnormal(.05))
quietly arch r500, arch(1) garch(1) distribution(t) $tight
parch ex19_2_garch_t

* Example 19.3: location-scale t by ML (fitdistr), VaR and ES at alpha = .05
quietly mlexp (lngamma(({df}+1)/2) - lngamma({df}/2) - 0.5*ln(_pi*{df}) - ln({s}) ///
    - ({df}+1)/2*ln(1 + ((r500 - {m})/{s})^2/{df})), from(m=0 s=.007 df=3) ///
    technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
foreach p in m s df {
    file write pfile "ex19_3_fitdistr,`p'," %21.0g (_b[`p':_cons]) "," %21.0g (_se[`p':_cons]) _n
}
file write pfile "ex19_3_fitdistr,_N," %21.0g (e(N)) "," _n
scalar tm = _b[m:_cons]
scalar ts = _b[s:_cons]
scalar tdf = _b[df:_cons]
scalar qa = invt(tdf, .05)
pnum ex19_3_var_t VaR_par -20000*(tm+ts*qa) ES_par 20000*(-tm+ts*tden(tdf,qa)/.05*(tdf+qa^2)/(tdf-1))

parity_close
