* 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 13 -- time series:
* AR forecasts of China's GDP, an ADL model of the Great Wall frontier, VARs
* of inflation and unemployment, trends and seasonal dummies (Chapter_13.do).
* The .irf files of irf create and varbasic are written to c(tmpdir), not to
* the do-file folder (varbasic always writes _varbasic.irf in the current
* directory, so it runs there).
clear all
do cq_setup.do
parity_open ch13

* 13.1  China's GDP growth: autocorrelations
use "$cq/gdp_china.dta", clear
tsset year
gen lny=log(y)
gen dlny=d.lny
gen g=(y-l.y)/l.y
corrgram dlny
matrix AC = r(AC)
matrix PAC = r(PAC)
matrix Q = r(Q)
forvalues k = 1/`r(lags)' {
    pnum sec13_1_corrgram ac`k' AC[1,`k'] pac`k' PAC[1,`k'] q`k' Q[1,`k']
}

* 13.2  AR(1) forecast of 2013
reg dlny l.dlny if year<2013, r
pex sec13_2_ar1
predict dlny1
pnum sec13_2_fcast dlny1 dlny1[36] yhat exp(lny[35]+dlny1[36]) err y[36]-exp(lny[35]+dlny1[36])

* 13.3  Lag length by information criteria; AR(2) forecast
quietly reg dlny l.dlny if year<2013, r
estat ic
matrix S = r(S)
pnum sec13_3_ic_ar1 N S[1,1] ll S[1,3] aic S[1,5] bic S[1,6]
reg dlny l(1/2).dlny if year<2013, r
pex sec13_3_ar2
estat ic
matrix S = r(S)
pnum sec13_3_ic_ar2 N S[1,1] ll S[1,3] aic S[1,5] bic S[1,6]
reg dlny l(1/3).dlny if year<2013, r
pex sec13_3_ar3
estat ic
matrix S = r(S)
pnum sec13_3_ic_ar3 N S[1,1] ll S[1,3] aic S[1,5] bic S[1,6]
quietly reg dlny l(1/2).dlny if year<2013, r
predict dlny2
pnum sec13_3_fcast dlny2 dlny2[36] yhat exp(lny[35]+dlny2[36]) err y[36]-exp(lny[35]+dlny2[36])

* 13.4  ADL model of the frontier; long-run multiplier of drought
use "$cq/border.dta", clear
tsset decade
reg border l(1/2).border l.drought diff age rival wall unified, r
pex sec13_4_adl
* dis -.6333046/(1-1.518284+.5586965)
nlcom _b[L.drought]/(1-_b[L.border]-_b[L2.border])
pnl sec13_4_lrm

* 13.7  Univariate VARs of GDP growth and their impulse responses
use "$cq/gdp_china.dta", clear
gen lny=log(y)
gen dlny=d.lny
local here "`c(pwd)'"
foreach p in 1 2 {
    quietly cd "`c(tmpdir)'"
    if `p' == 1 varbasic dlny if year<2013, lags(1) irf
    else varbasic dlny if year<2013, irf
    quietly cd "`here'"
    pex sec13_7_var`p', eq(dlny)
    preserve
    use "`c(tmpdir)'/_varbasic.irf", clear
    sort step
    forvalues s = 0/8 {
        pnum sec13_7_var`p'_irf irf`s' irf[`s'+1] oirf`s' oirf[`s'+1]
    }
    restore
}

* 13.11  VAR of the change in inflation and unemployment
use "$cq/macro_swatson.dta", clear
varsoc dinf unem
matrix S = r(stats)
forvalues p = 0/4 {
    pnum sec13_11_varsoc`p' ll S[`p'+1,2] fpe S[`p'+1,6] aic S[`p'+1,7] hqic S[`p'+1,8] sbic S[`p'+1,9]
    if `p' > 0 pnum sec13_11_varsoc`p' lr S[`p'+1,3]
}
var dinf unem, lags(1/2)
pex sec13_11_var_dinf, eq(dinf)
pex sec13_11_var_unem, eq(unem)
varwle
matrix W = r(chi2)
pnum sec13_11_varwle dinf1 W[1,1] dinf2 W[2,1] unem1 W[1,2] unem2 W[2,2] all1 W[1,3] all2 W[2,3]
varlmar
matrix L = r(lm)
pnum sec13_11_varlmar lag1 L[1,2] lag2 L[2,2]
varstable
matrix M = r(Modulus)
matrix R = r(Re)
pnum sec13_11_varstable mod1 M[1,1] mod2 M[1,2] mod3 M[1,3] mod4 M[1,4] re1 R[1,1] re4 R[1,4]
vargranger
matrix G = r(gstats)
pnum sec13_11_vargranger dinf_unem G[1,1] unem_dinf G[3,1]

irf create iu, set("`c(tmpdir)'/cq13macro", replace)
irf create ui, order(unem dinf) replace
preserve
use "`c(tmpdir)'/cq13macro.irf", clear
foreach o in iu ui {
    foreach imp in dinf unem {
        foreach res in dinf unem {
            forvalues s = 0/8 {
                quietly summarize oirf if irfname == "`o'" & impulse == "`imp'" & response == "`res'" & step == `s', meanonly
                pnum sec13_11_oirf_`o' `imp'_`res'_s`s' r(mean)
            }
        }
    }
}
restore

quietly cd "`c(tmpdir)'"
varbasic dinf unem if quarter<tq(1999q1), lags(1/2) nograph
quietly cd "`here'"
pex sec13_11_vb_dinf, eq(dinf)
pex sec13_11_vb_unem, eq(unem)
fcast compute f_, step(13)
foreach v in dinf unem {
    forvalues h = 1/13 {
        quietly summarize f_`v' if quarter == tq(1998q4) + `h', meanonly
        local fv = r(mean)
        quietly summarize f_`v'_se if quarter == tq(1998q4) + `h', meanonly
        file write pfile "sec13_11_fcast_`v',h`h'," %21.0g (`fv') "," %21.0g (r(mean)) _n
    }
}

* 13.12  Trends
clear
set obs 100
gen t=_n
gen t2=t^2
corr t t2
psc sec13_12_corr r(rho)

use "$cq/gdp_china.dta", clear
tsset year
gen t=_n
gen lny=log(y)
reg lny l(1/2).lny t if year<2013, r
pex sec13_12_trend
predict lny3
pnum sec13_12_fcast lny3 lny3[36] yhat exp(lny3[36]) err y[36]-exp(lny3[36])

* 13.13  Seasonal adjustment with monthly dummies
use "$cq/airpassengers.dta", clear
tsset time
gen month=month((dofm(time)))
tab month,gen(m)
reg airpassengers m2-m12
pex sec13_13_seasonal
predict air_sa,r
sum airpassengers
gen airpassengers_sa = air_sa+r(mean)
psc sec13_13_mean r(mean)
quietly sum airpassengers_sa
pnum sec13_13_sa mean r(mean) sd r(sd) min r(min) max r(max)

parity_close
