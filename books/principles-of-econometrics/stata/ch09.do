* Principles of Econometrics (5th ed.), Chapter 9: regression with time-series
* data, stationary variables -- Stata reference run of chap09.do (Adkins and
* Hill). The datasets are quarterly with consecutive rows.
clear all
do poe_setup.do
parity_open ch09
capture program drop tsuse
program define tsuse
    args name
    use "$poe/`name'", clear
    gen date = qofd(dateid01)
    format %tq date
    tsset date
end

* Examples 9.2-9.3  Sample autocorrelations of unemployment and growth
tsuse usmacro
corrgram u, lags(24)
matrix AC = r(AC)
matrix Q = r(Q)
forvalues k = 1/24 {
    psc ex9_2_ac`k' AC[1, `k']
}
psc ex9_2_q24 Q[1, 24]
corrgram g, lags(5)
matrix AC = r(AC)
forvalues k = 1/5 {
    psc ex9_3_ac`k' AC[1, `k']
}

* Example 9.5  An AR(2) model for unemployment
reg u L.u L2.u
pex ex9_5

* Example 9.6  Forecasting with the AR(2): three quarters ahead
scalar uhat1 = _b[_cons]+_b[L1.u]*u[273]+_b[L2.u]*u[272]
scalar uhat2 = _b[_cons]+_b[L1.u]*uhat1+_b[L2.u]*u[273]
scalar uhat3 = _b[_cons]+_b[L1.u]*uhat2+_b[L2.u]*uhat1
scalar var = e(rmse)^2
psc ex9_6_f1 uhat1
psc ex9_6_f2 uhat2
psc ex9_6_f3 uhat3
psc ex9_6_se1 sqrt(var)
psc ex9_6_se2 sqrt(var*(1+(_b[L1.u])^2))
psc ex9_6_se3 sqrt(var*((_b[L1.u]^2+_b[L2.u])^2+1+_b[L1.u]^2))
arima u in 3/273, ar(1/2)
pex ex9_6_arima_mean
pex ex9_6_arima_ar, eq(ARMA)

* Example 9.7  Forecasting with an ARDL(2,1)
reg u L(1/2).u L.g
pex ex9_7
scalar uhat1 = _b[_cons]+_b[L1.u]*u[273]+_b[L2.u]*u[272]+_b[L1.g]*g[273]
scalar uhat2 = _b[_cons]+_b[L1.u]*uhat1+_b[L2.u]*u[273]+_b[L1.g]*0.869
scalar uhat3 = _b[_cons]+_b[L1.u]*uhat2+_b[L2.u]*uhat1+_b[L1.g]*1.069
psc ex9_7_f1 uhat1
psc ex9_7_f2 uhat2
psc ex9_7_f3 uhat3

* Example 9.8  Choosing lag lengths: AIC and SC (the authors' modelselect
* program ignores its if condition, so each model uses its own sample)
forvalues p = 1/8 {
    quietly regress L(0/`p').u
    psc ex9_8_ar`p'_aic ln(e(rss)/e(N)) + 2*e(rank)/e(N)
    psc ex9_8_ar`p'_sc ln(e(rss)/e(N)) + e(rank)*ln(e(N))/e(N)
}
forvalues q = 1/8 {
    forvalues p = 1/8 {
        quietly regress L(0/`p').u L(1/`q').g
        psc ex9_8_ardl`p'`q'_aic ln(e(rss)/e(N)) + 2*e(rank)/e(N)
        psc ex9_8_ardl`p'`q'_sc ln(e(rss)/e(N)) + e(rank)*ln(e(N))/e(N)
    }
}

* Example 9.9  Granger causality
reg L(0/2).u L.g
test L.g
psc ex9_9_f1 r(F)
reg L(0/2).u L(1/4).g
pex ex9_9
test (L1.g)(L2.g)(L3.g)(L4.g)
psc ex9_9_f4 r(F)

* Example 9.12  Breusch-Godfrey LM tests
foreach m in 1 2 {
    reg L(0/`m').u L.g
    forvalues k = 1/4 {
        estat bgodfrey, lags(`k')
        psc ex9_12_ardl`m'1_bg`k' el(r(chi2), 1, 1)
    }
}

* Example 9.13  Okun's law with distributed lags (Australia)
tsuse okun5_aus
reg D.u L(0/5).g
pex ex9_13_lag5
reg D.u L(0/4).g
pex ex9_13
scalar g4 = _b[g]+_b[L1.g]+_b[L2.g]+_b[L3.g]+_b[L4.g]
psc ex9_13_total g4
psc ex9_13_growth _b[_cons]/g4

* Examples 9.14-9.15  The Phillips curve: HAC, NLS for AR(1) errors, FGLS, ML
tsuse phillips5_aus
regress inf du
pex ex9_14
estat dwatson
psc ex9_14_dw r(dw)
regress inf du, vce(robust)
pex ex9_14_robust
newey inf du, lag(4)
pex ex9_14_newey
nl (inf = {b1}*(1-{rho}) + {b2}*du + {rho}*L.inf - {rho}*{b2}*(L.du)), variables(inf du L.inf L.du)
pall ex9_15_nls
prais inf du, corc twostep
pex ex9_15_fgls
psc ex9_15_fgls_rho e(rho)
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arima inf du, ar(1)
pex ex9_15_ml_mean
pex ex9_15_ml_ar, eq(ARMA)

* Example 9.16  A consumption function: multipliers and an LM test
tsuse cons_inc
reg D.cons L.D.cons D.y
pex ex9_16
forvalues k = 1/4 {
    estat bgodfrey, lags(`k')
    psc ex9_16_bg`k' el(r(chi2), 1, 1)
}
psc ex9_16_total _b[D.y]/(1-_b[LD.cons])

* Example 9.17  Multipliers of an ARDL(2,1) for Okun's law
tsuse okun5_aus
reg D.L(0/2).u L(0/1).g
pex ex9_17
gen mult = _b[g] in 1
replace mult = L.mult*_b[L1.D.u]+_b[L1.g] in 2
replace mult = L.mult*_b[L1.D.u]+L2.mult*_b[L2.D.u] in 3/20
forvalues k = 1/12 {
    psc ex9_17_mult`k' mult[`k']
}
parity_close
