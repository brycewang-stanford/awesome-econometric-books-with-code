* Greene, Econometric Analysis (8th ed.), Chapter 21 (ch21.do).
* Needs kpss (SSC).
clear all
do gr_setup.do
parity_open ch21

grload F21.1
generate t = _n
tsset t
foreach v in Y M1 P {
    generate double ln`v' = ln(`v')
}

* 21.1 unit root tests
foreach v in lnY lnM1 lnP {
    dfuller `v', trend lags(4)
    local adf = r(Zt)
    pperron `v', trend lags(4)
    local zt = r(Zt)
    local zr = r(Zrho)
    kpss `v', maxlag(4)
    local kp = r(kpss4)
    pnum sec21_1_`v' adf `adf' pp_zt `zt' pp_zrho `zr' kpss `kp'
}

* 21.2 Engle-Granger
regress lnM1 lnY lnP
pex sec21_2_ols
predict double e, residuals
dfuller e, noconstant lags(4)
psc sec21_2_eg r(Zt)

* 21.3 Johansen
vecrank lnM1 lnY lnP, lags(2) trend(constant)
matrix T = e(trace)
pnum sec21_3 r0 T[1,1] r1 T[1,2] r2 T[1,3]

parity_close
