* Colonescu, Principles of Econometrics with R, Chapter 13 (ch13.do).
clear all
do rp_setup.do
parity_open ch13

use "$rp/gdp.dta", clear
gen t = _n
tsset t
dfuller usa, trend lags(4)
local a1 = r(Zt)
dfuller aus, trend lags(4)
local a2 = r(Zt)
dfuller D.usa, trend lags(4)
local a3 = r(Zt)
dfuller D.aus, trend lags(4)
pnum sec13_2_adf usa `a1' aus `a2' dusa `a3' daus r(Zt)
regress aus usa, noconstant
pex sec13_2_cint1
predict ehat, resid
regress D.ehat L.ehat, noconstant
pex sec13_2_cint2
regress D.aus L.ehat
pex sec13_2_vecaus
regress D.usa L.ehat
pex sec13_2_vecusa

use "$rp/fred.dta", clear
gen t = _n
tsset t
dfuller c, trend lags(5)
local a1 = r(Zt)
dfuller y, trend lags(5)
local a2 = r(Zt)
dfuller D.c, trend lags(5)
local a3 = r(Zt)
dfuller D.y, trend lags(5)
local a4 = r(Zt)
regress c y
pex sec13_3_coint
predict ehat, resid
dfuller ehat, trend lags(5)
pnum sec13_3_adf c `a1' y `a2' dc `a3' dy `a4' ehat r(Zt)

gen Dc = D.c
gen Dy = D.y
var Dc Dy, lags(1) dfk
foreach eq in Dc Dy {
    file write pfile "sec13_3_var_`eq',L1.Dc," %21.0g (_b[`eq':L.Dc]) "," %21.0g (_se[`eq':L.Dc]) _n
    file write pfile "sec13_3_var_`eq',L1.Dy," %21.0g (_b[`eq':L.Dy]) "," %21.0g (_se[`eq':L.Dy]) _n
    file write pfile "sec13_3_var_`eq',_cons," %21.0g (_b[`eq':_cons]) "," %21.0g (_se[`eq':_cons]) _n
}
irf create r1, set("`c(tmpdir)'/ch13irf", replace) step(10)
preserve
use "`c(tmpdir)'/ch13irf.irf", clear
sort impulse response step
forvalues j = 1/`=_N' {
    file write pfile "sec13_4_irf,`=impulse[`j']'_`=response[`j']'_`=step[`j']'," %21.0g (oirf[`j']) ",0" _n
}
drop if step == 0
forvalues j = 1/`=_N' {
    file write pfile "sec13_4_fevd,`=impulse[`j']'_`=response[`j']'_`=step[`j']'," %21.0g (fevd[`j']) ",0" _n
}
restore

parity_close
