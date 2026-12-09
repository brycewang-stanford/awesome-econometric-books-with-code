* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 18 --
* Stata reference run (ch18.do).
clear all
do hr_setup.do
parity_open ch18

* ---- Example 18.1: geometric and rational distributed lags
use "$hd/hseinv.dta", clear
regress linvpc t
predict double linvpc_det, residuals
tsset t
regress linvpc_det gprice L.linvpc_det
pex ex18_1_koyck
scalar lrp_k = _b[gprice]/(1 - _b[L.linvpc_det])
regress linvpc_det gprice L.linvpc_det L.gprice
pex ex18_1_rational
scalar lrp_r = (_b[gprice] + _b[L.gprice])/(1 - _b[L.linvpc_det])
pnum ex18_1_lrp koyck lrp_k rational lrp_r

* ---- Example 18.4: ADF test for log GDP
use "$hd/inven.dta", clear
generate double lgdp = log(gdp)
tsset year
generate trend = _n
regress D.lgdp L.lgdp LD.lgdp trend
pex ex18_4
dfuller lgdp, trend lags(1)
pnum ex18_4_adf statistic r(Zt)
psc ex18_4_adf_pval r(p)
* dfuller, regress prints the ADF regression but leaves no e(b): the same regression,
* with dfuller's trend (the time variable minus its minimum)
dfuller lgdp, trend lags(1) regress
quietly summarize year
generate long _trend = year - r(min)
regress D.lgdp L.lgdp LD.lgdp _trend
pex ex18_4_adf_reg

* ---- spurious regression: the saved draws, closed-form simple regression
mata:
X = hp_draws("ch18_spurious", 10000, 100)
Z = X[., 1..50]
Y = X[., 51..100]
for (j = 2; j <= 50; j++) {
    Y[., j] = Y[., j-1] + Y[., j]
    Z[., j] = Z[., j-1] + Z[., j]
}
xm = rowsum(Z) :/ 50
ym = rowsum(Y) :/ 50
XD = Z :- xm
b1 = rowsum(XD :* Y) :/ rowsum(XD:^2)
b0 = ym - b1 :* xm
U = Y :- b0 :- b1 :* Z
se = sqrt(rowsum(U:^2) :/ 48 :/ rowsum(XD:^2))
p = 2 :* ttail(48, abs(b1 :/ se))
st_numscalar("n_small", sum(p :<= 0.05))
st_numscalar("n_great", sum(p :> 0.05))
end
pnum sec18_3_spurious2 smaller n_small greater n_great
clear
set obs 50
mata: S = hp_draws("ch18_spurious1", 2, 50); st_store(., st_addvar("double", ("y", "x")), (runningsum(S[1, .]'), runningsum(S[2, .]')))
regress y x
pex sec18_3_spurious1

* ---- Example 18.8: forecasts of the unemployment rate
use "$hd/phillips.dta", clear
regress unem unem_1 if year <= 1996
pex ex18_8_m1
ppred ex18_8_pred1, first(50) last(56) kind(stdf)
predict double f1, xb
regress unem unem_1 inf_1 if year <= 1996
pex ex18_8_m2
ppred ex18_8_pred2, first(50) last(56) kind(stdf)
predict double f2, xb
generate double e1 = unem - f1 if year > 1996
generate double e2 = unem - f2 if year > 1996
foreach k in 1 2 {
    generate double e`k'sq = e`k'^2
    generate double e`k'abs = abs(e`k')
    summarize e`k'sq, meanonly
    scalar rmse`k' = sqrt(r(mean))
    summarize e`k'abs, meanonly
    scalar mae`k' = r(mean)
}
pnum ex18_8_accuracy rmse1 rmse1 rmse2 rmse2 mae1 mae1 mae2 mae2

parity_close
