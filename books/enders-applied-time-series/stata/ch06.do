* Enders, Applied Econometric Time Series (4th ed.), Chapter 6 (ch06.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch06

capture program drop pegadf
program define pegadf
    * pegadf <id> <residual var> <lags>: ADF regression of residuals without a constant
    args id e k
    capture drop de__
    quietly gen double de__ = D.`e'
    if `k' == 0 quietly regress de__ L.`e', noconstant
    else quietly regress de__ L.`e' L(1/`k').de__, noconstant
    pex `id'
    drop de__
end

* pages 364-368: Engle-Granger
import delimited using "$csv/coint6.csv", clear asdouble
gen t = _n
tsset t
foreach k in 0 4 {
    foreach v in y z w {
        quietly dfuller `v', lags(`k')
        psc sec6_364_df_`v'`k' r(Zt)
    }
}
regress y z w
pex sec6_364_eg_y
predict double ey, residuals
regress z y w
pex sec6_364_eg_z
predict double ez, residuals
regress w y z
pex sec6_364_eg_w
predict double ew, residuals
foreach v in y z w {
    foreach k in 0 4 {
        pegadf sec6_364_egadf_`v'`k' e`v' `k'
    }
}
quietly regress D.ey L.ey, noconstant
psc sec6_364_egranger_y0 _b[L.ey]/_se[L.ey]
quietly regress D.ey L.ey L(1/4).D.ey, noconstant
psc sec6_364_egranger_y4 _b[L.ey]/_se[L.ey]
foreach v in y z w {
    regress D.`v' L.ew L.D.y L.D.z L.D.w
    pex sec6_364_vecm_`v'
}

* pages 389-393: Johansen
varsoc y z w, maxlag(6)
matrix S = r(stats)
local p 0
local best .
forvalues i = 1/7 {
    if S[`i',7] < `best' {
        local best = S[`i',7]
        local p = `i' - 1
    }
}
psc sec6_389_lag `p'
vecrank y z w, lags(`p') trend(rconstant) max
matrix L = e(lambda)
matrix TR = e(trace)
matrix MX = e(max)
pnum sec6_389_johansen eig1 L[1,1] eig2 L[1,2] eig3 L[1,3] trace0 TR[1,1] trace1 TR[1,2] trace2 TR[1,3] max0 MX[1,1] max1 MX[1,2] max2 MX[1,3]
vec y z w, lags(`p') trend(rconstant) rank(1)
matrix BE = e(beta)
pnum sec6_389_beta z BE[1,2] w BE[1,3] cons BE[1,4]
local llu = e(ll)
constraint define 1 [_ce1]y = 1
constraint define 2 [_ce1]_cons = 0
constraint define 3 [_ce1]z = 1
constraint define 4 [_ce1]w = -1
vec y z w, lags(`p') trend(rconstant) rank(1) bconstraints(1 2)
psc sec6_389_lr_cons0 2*(`llu' - e(ll))
vec y z w, lags(`p') trend(rconstant) rank(1) bconstraints(1 3 4)
psc sec6_389_lr_ppp 2*(`llu' - e(ll))
* a fully known vector (1, 1, -1, 0) leaves nothing for vec to estimate: the restricted
* model is the VAR in differences with the known error-correction term, no constant
gen double ecb = y + z - w
gen double dy = D.y
gen double dz = D.z
gen double dw = D.w
var dy dz dw, lags(1/`=`p'-1') exog(L.ecb) noconstant
psc sec6_389_lr_both 2*(`llu' - e(ll))

* pages 397-401: long and short rates
import delimited using "$csv/quarterly.csv", clear asdouble
gen t = _n
tsset t
regress r10 tbill
pex sec6_397_eg_r10
predict double er10, residuals
pegadf sec6_397_egadf_r10 er10 1
regress tbill r10
pex sec6_397_eg_tbill
predict double etbill, residuals
pegadf sec6_397_egadf_tbill etbill 1
vecrank r10 tbill, lags(1) trend(rconstant) max
matrix L = e(lambda)
matrix TR = e(trace)
matrix MX = e(max)
vec r10 tbill, lags(1) trend(rconstant) rank(1)
matrix BE = e(beta)
pnum sec6_397_johansen eig1 L[1,1] eig2 L[1,2] trace0 TR[1,1] trace1 TR[1,2] max0 MX[1,1] tbill BE[1,2] cons BE[1,3]
gen double dlong = D.r10
gen double dshort = D.tbill
forvalues s = 1/6 {
    forvalues l = 1/6 {
        quietly regress dlong L.r10 L.tbill dshort L(1/`l').dlong L(1/`s').dshort if t >= 8
        pnum sec6_397_ardl_grid aic_s`s'_l`l' e(N)*ln(e(rss)/e(N))+2*(e(df_m)+1)
    }
}
regress dlong L.r10 L.tbill dshort L(1/6).dlong L(1/6).dshort
pex sec6_397_ardl
lincom L.r10 + L.tbill
psc sec6_397_ardl_sum r(t)
psc sec6_397_ardl_sum_est r(estimate)

parity_close
