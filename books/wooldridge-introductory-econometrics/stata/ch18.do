* Wooldridge, Introductory Econometrics (7e), Chapter 18 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch18.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch18

* Example 18.1: geometric and rational distributed lags
bcuse hseinv, clear nodesc
tsset year
regress linvpc t
predict linvpc_dt, residuals
regress linvpc_dt gprice L.linvpc_dt
pex ex18_1_gdl
psc ex18_1_lrp_gdl _b[gprice]/(1-_b[L.linvpc_dt])
regress linvpc_dt gprice L.linvpc_dt L.gprice
pex ex18_1_rdl
psc ex18_1_lrp_rdl (_b[gprice]+_b[L.gprice])/(1-_b[L.linvpc_dt])

* Example 18.2: Dickey-Fuller test for the three-month T-bill rate
bcuse intqrt, clear nodesc
gen t = _n
tsset t
regress cr3 r3_1
pex ex18_2
dfuller r3
psc ex18_2_t r(Zt)

* Example 18.6: cointegrating parameter, OLS and leads and lags
regress r6 r3
pex ex18_6_ols
regress r6 r3 D.r3 LD.r3 FD.r3
pex ex18_6_dols

* Example 18.7: error correction model for holding yields
regress chy6 chy3_1 L.hy6hy3_1
pex ex18_7

* Example 18.3: augmented Dickey-Fuller test for inflation, through 1996
* bcuse's phillips.dta is the 6th-edition file (1948-1996). The 7th edition,
* like the Python wooldridge package, runs to 2003: append those seven years
* (values from the wooldridge package) so both runs use the same data.
bcuse phillips, clear nodesc
matrix X = (1997, 4.9, 2.3 \ 1998, 4.5, 1.6 \ 1999, 4.2, 2.2 \ 2000, 4.0, 3.4 \ ///
            2001, 4.8, 2.8 \ 2002, 5.8, 1.6 \ 2003, 6.0, 2.3)
local n = _N
set obs `=`n' + rowsof(X)'
forvalues i = 1/`=rowsof(X)' {
    local r = `n' + `i'
    replace year = X[`i', 1] in `r'
    replace unem = X[`i', 2] in `r'
    replace inf  = X[`i', 3] in `r'
}
tsset year
replace unem_1 = L.unem if missing(unem_1) & year > 1948
replace inf_1  = L.inf  if missing(inf_1)  & year > 1948

dfuller inf if year <= 1996, lags(1)
psc ex18_3_t r(Zt)
regress D.inf L.inf LD.inf if year <= 1996
psc ex18_3_rho _b[L.inf]

* Example 18.8: forecasting the unemployment rate
regress unem unem_1 if year <= 1996
pex ex18_8_ar1
predict f1, xb
predict sef1, stdf
summarize f1 if year == 1997, meanonly
psc ex18_8_f_ar1 r(mean)
summarize sef1 if year == 1997, meanonly
psc ex18_8_sef_ar1 r(mean)

regress unem unem_1 inf_1 if year <= 1996
pex ex18_8_adl
predict f2, xb
predict sef2, stdf
summarize f2 if year == 1997, meanonly
psc ex18_8_f_adl r(mean)
summarize sef2 if year == 1997, meanonly
psc ex18_8_sef_adl r(mean)

* Example 18.9: out-of-sample RMSE and MAE, 1997-2003
foreach m in 1 2 {
    gen e`m' = unem - f`m' if year > 1996
    gen e`m'sq = e`m'^2
    gen ae`m' = abs(e`m')
}
summarize e1sq, meanonly
psc ex18_9_rmse_ar1 sqrt(r(mean))
summarize e2sq, meanonly
psc ex18_9_rmse_adl sqrt(r(mean))
summarize ae1, meanonly
psc ex18_9_mae_ar1 r(mean)
summarize ae2, meanonly
psc ex18_9_mae_adl r(mean)

* Example 18.10: two-year-ahead forecast of unemployment for 1998
summarize inf if year == 1996, meanonly
scalar inf96 = r(mean)
summarize f2 if year == 1997, meanonly
scalar unem97hat = r(mean)
regress inf inf_1 if year <= 1996
pex ex18_10_inf_ar1
scalar inf97hat = _b[_cons] + _b[inf_1]*inf96
psc ex18_10_inf1997 inf97hat
quietly regress unem unem_1 inf_1 if year <= 1996
psc ex18_10_unem1998 _b[_cons] + _b[unem_1]*unem97hat + _b[inf_1]*inf97hat

* Section 18.5: VAR(1) in unem and inf, through 1996
var unem inf if year <= 1996, lags(1)
psc sec18_5_var_unem_inf1 _b[unem:L.inf]
psc sec18_5_var_unem_inf1_se _se[unem:L.inf]
psc sec18_5_var_inf_unem1 _b[inf:L.unem]
psc sec18_5_var_inf_unem1_se _se[inf:L.unem]
vargranger
matrix G = r(gstats)
psc sec18_5_granger_inf G[1,1]

* Example 18.4: unit root in log real GDP, with a trend
bcuse inven, clear nodesc
tsset year
gen lgdp = ln(gdp)
dfuller lgdp, trend lags(1)
psc ex18_4_t r(Zt)

* Example 18.5: Engle-Granger test, fertility and personal exemption
bcuse fertil3, clear nodesc
tsset year
regress gfr pe t
predict u, residuals
regress D.u L.u LD.u, noconstant
psc ex18_5_t _b[L.u]/_se[L.u]

parity_close
