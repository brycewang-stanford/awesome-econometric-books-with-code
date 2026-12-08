* Daníelsson, Financial Risk Forecasting, Chapter 8 (ch08.do).
clear all
do frf_setup.do
parity_open ch08

import delimited using "$csv/index.csv", clear asdouble
gen double y = ln(index) - ln(index[_n-1])
drop in 1
gen t = _n
tsset t

* Listings 8.3-8.17: EWMA, MA and HS VaR, backtests, ES backtest (Mata)
mata:
real scalar bern_test(real scalar p, real colvector v)
{
    real scalar lv, sv, al, bl
    lv = rows(v); sv = sum(v)
    al = ln(p)*sv + ln(1-p)*(lv-sv)
    bl = ln(sv/lv)*sv + ln(1-sv/lv)*(lv-sv)
    return(-2*(al-bl))
}
real scalar ind_test(real colvector V)
{
    real colvector a, b
    real scalar v00, v01, v10, v11, p00, p01, p10, p11, hp, al, bl
    a = V[1::rows(V)-1]; b = V[2::rows(V)]
    v00 = sum(a:==0 :& b:==0); v01 = sum(a:==0 :& b:==1)
    v10 = sum(a:==1 :& b:==0); v11 = sum(a:==1 :& b:==1)
    p00 = v00/(v00+v01); p01 = v01/(v00+v01); p10 = v10/(v10+v11); p11 = v11/(v10+v11)
    hp = (v01+v11)/(v00+v01+v10+v11)
    al = ln(1-hp)*(v00+v10) + ln(hp)*(v01+v11)
    bl = ln(p00)*v00 + ln(p01)*v01 + ln(p10)*v10 + ln(p11)*v11
    return(-2*(al-bl))
}
y = st_data(., "y")
n = rows(y); WE = 1000; p = 0.01; l1 = ceil(WE*p); lam = 0.94; z = invnormal(p)
s11 = variance(y)
for (t = 2; t <= WE; t++) s11 = lam*s11 + (1-lam)*y[t-1]^2
st_numscalar("init", s11)
VaR = J(n, 3, .)
for (t = WE+1; t <= n; t++) {
    w = y[t-WE::t-1]
    s11 = lam*s11 + (1-lam)*y[t-1]^2
    VaR[t,1] = -z*sqrt(s11)
    VaR[t,2] = -sqrt(variance(w))*z
    ws = sort(w, 1)
    VaR[t,3] = -ws[l1]
}
ya = y[WE+1::n]
R = J(3, 6, .)
for (i = 1; i <= 3; i++) {
    Va = VaR[WE+1::n, i]
    v = ya :< -Va
    R[i,1] = sum(v)/(p*(n-WE))
    R[i,2] = sqrt(variance(Va))
    R[i,3] = bern_test(p, v)
    R[i,4] = 1 - chi2(1, R[i,3])
    R[i,5] = ind_test(v)
    R[i,6] = 1 - chi2(1, R[i,5])
}
st_matrix("R", R)
E = J(n, 2, .); V2 = J(n, 2, .)
for (t = WE+1; t <= n; t++) {
    w = y[t-WE::t-1]
    s11 = lam*s11 + (1-lam)*y[t-1]^2
    V2[t,1] = -z*sqrt(s11)
    E[t,1] = sqrt(s11)*normalden(z)/p
    ws = sort(w, 1)
    V2[t,2] = -ws[l1]
    E[t,2] = -mean(ws[1::l1])
}
nes = J(1, 2, .)
for (i = 1; i <= 2; i++) {
    q = selectindex(ya :<= -V2[WE+1::n, i])
    Ei = E[WE+1::n, i]
    nes[i] = mean(ya[q] :/ -Ei[q])
}
st_matrix("NES", nes)
end
psc ex8_3_init init
local j = 0
foreach m in ewma ma hs {
    local ++j
    pnum ex8_7_vr_`m' VR R[`j',1] vol R[`j',2]
    pnum ex8_13_`m' bern R[`j',3] bern_p R[`j',4] ind R[`j',5] ind_p R[`j',6]
}
pnum ex8_17_nes ewma NES[1,1] hs NES[1,2]

* Listing 8.5, GARCH(1,1): every 50th window, fitted to the returns in percent.
* Each window is fitted on its own (keep in t1/t2), as the book does: with
* arch ... in t1/t2 on the full data Stata starts the variance recursion
* differently and reaches another maximum (first window: log likelihood
* -1276.626 against -1276.460 on the 1000 observations alone).
gen double y100 = 100*y
local j = 0
forvalues t = 1001(50)`=_N' {
    local ++j
    preserve
    quietly keep in `=`t'-1000'/`=`t'-1'
    * Newton-Raphson from Stata's default start can stop at a lower local
    * maximum (window 91: log likelihood -1108.331 against -1107.210); fit
    * also with BHHH first and keep the fit with the higher likelihood.
    quietly arch y100, noconstant arch(1) garch(1) technique(bhhh 20 nr 200) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) vce(oim)
    estimates store bh
    quietly arch y100, noconstant arch(1) garch(1) $tight
    scalar llnr = e(ll)
    quietly estimates restore bh
    if llnr > e(ll) quietly arch y100, noconstant arch(1) garch(1) $tight
    quietly predict double h, variance
    scalar s2 = _b[ARCH:_cons] + _b[ARCH:L.arch]*y100[_N]^2 + _b[ARCH:L.garch]*h[_N]
    scalar ll = e(ll)
    scalar ab = _b[ARCH:L.arch] + _b[ARCH:L.garch]
    restore
    pnum ex8_5_garch_var v`j' -sqrt(s2)/100*invnormal(0.01)
    pnum ex8_5_garch_ll ll`j' ll
    pnum ex8_5_garch_persist ab`j' ab
}

parity_close
