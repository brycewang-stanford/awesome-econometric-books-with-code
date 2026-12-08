* Daníelsson, Financial Risk Forecasting, Chapter 5 (ch05.do).
clear all
do frf_setup.do
parity_open ch05

import delimited using "$csv/stocks.csv", clear asdouble
foreach v in a b c {
    gen double r`v' = ln(`v') - ln(`v'[_n-1])
}
drop in 1
gen t = _n
tsset t
local op = ceil(_N*0.01)

* Listings 5.3-5.7: historical simulation
preserve
sort ra
psc ex5_3_hs -ra[`op']*1000
quietly summarize ra in 1/`op'
psc ex5_7_es_hs -r(mean)*1000
restore
preserve
gen double yp = 0.3*ra + 0.2*rb + 0.5*rc
sort yp
psc ex5_5_hs_port -yp[`op']*1000
restore

* Listings 5.9-5.17: normal VaR and ES
quietly summarize ra
scalar sd1 = r(sd)
psc ex5_9_normal -sd1*invnormal(0.01)*1000
quietly correlate ra rb rc, covariance
matrix C = r(C)
matrix w = (0.3 \ 0.2 \ 0.5)
matrix V = w'*C*w
psc ex5_11_port_normal -sqrt(V[1,1])*invnormal(0.01)*1000
psc ex5_15_es_normal sd1*normalden(invnormal(0.01))/0.01*1000
mata:
real scalar integrand(real scalar q) return(q*normalden(q))
Q = Quadrature()
Q.setEvaluator(&integrand())
Q.setLimits((-40, invnormal(0.01)))
st_numscalar("integral", Q.integrate())
end
psc ex5_17_es_int -sd1*integral/0.01*1000

* Listing 5.19: moving-average VaR (window 20), last six days
local j = 0
forvalues t = `=_N-5'/`=_N' {
    local ++j
    quietly summarize ra in `=`t'-19'/`t'
    pnum ex5_19_ma v`j' -r(sd)*invnormal(0.01)*1000
}

* Listings 5.21-5.23: EWMA VaR, one asset and the portfolio
mata:
Y = st_data(., ("ra", "rb", "rc"))
n = rows(Y)
s11 = variance(Y[,1])
for (t = 2; t <= n; t++) s11 = 0.94*s11 + (1-0.94)*Y[t-1,1]^2
st_numscalar("s11", s11)
s = variance(Y)
for (t = 2; t <= n; t++) s = 0.94*s + (1-0.94)*Y[t-1,]'*Y[t-1,]
w = (0.3 \ 0.2 \ 0.5)
st_numscalar("sp2", w'*s*w)
end
psc ex5_21_ewma -invnormal(0.01)*sqrt(s11)*1000
psc ex5_23_ewma_port -sqrt(sp2)*invnormal(0.01)*1000

* Listing 5.25: GARCH(1,1) without a mean, fitted to the returns in percent
gen double y100 = 100*ra
arch y100, noconstant arch(1) garch(1) $tight
parch ex5_25_garch
psc ex5_25_garch_ll e(ll)
predict double h, variance
scalar s2 = _b[ARCH:_cons] + _b[ARCH:L.arch]*y100[_N]^2 + _b[ARCH:L.garch]*h[_N]
psc ex5_25_var -sqrt(s2)/100*invnormal(0.01)*1000

* Listing 5.13, Student-t VaR: no StatsPAI counterpart (shown, not compared)
gen double sy = 100*ra
capture noisily mlexp (lngamma((exp({lnnu})+1)/2) - lngamma(exp({lnnu})/2) - 0.5*ln(_pi*exp({lnnu})) - {lnsig} ///
    - (exp({lnnu})+1)/2*ln(1 + ((sy-{mu})/exp({lnsig}))^2/exp({lnnu}))), from(lnnu=1.5 lnsig=-0.5 mu=0)
capture noisily display "nu = " exp(_b[lnnu:_cons]) "  sigma = " exp(_b[lnsig:_cons])/100 ///
    "  VaR = " -exp(_b[lnsig:_cons])/100*invt(exp(_b[lnnu:_cons]), 0.01)*1000

parity_close
