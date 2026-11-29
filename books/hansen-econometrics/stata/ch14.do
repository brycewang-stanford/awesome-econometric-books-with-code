* Hansen, Econometrics, Chapter 14: time series -- Stata reference run of
* chapter14.do.
clear all
do hansen_setup.do
parity_open ch14

use "$h/FRED-QD", clear
tsset time
gen gdp = 100*(gdpc1/L.gdpc1 - 1)
gen c = pcndx
gen cg = 100*(c/L.c - 1)
gen inf = 100*(cpiaucsl/L.cpiaucsl - 1)
gen dinf = d.inf

capture program drop icx
program define icx
    args id
    quietly estat ic
    matrix S = r(S)
    psc `id'_aic S[1,5]
    psc `id'_bic S[1,6]
end

reg gdp if time >= tq(1980q1), r
pex sec14_22_gdp0
icx sec14_22_gdp0
newey gdp if time >= tq(1980q1), lag(5)
pex sec14_22_gdp0_nw
forvalues p = 1/4 {
    reg gdp L(1/`p').gdp if time >= tq(1980q1), r
    pex sec14_22_gdp`p'
    icx sec14_22_gdp`p'
    newey gdp L(1/`p').gdp if time >= tq(1980q1), lag(5)
    pex sec14_22_gdp`p'_nw
}

reg cg L(1/4).cg, r
pex sec14_26_cg
testparm L(1/4).cg
psc sec14_26_cg_F r(F)

reg dinf if time >= tq(1961q3), r
pex sec14_28_dinf0
icx sec14_28_dinf0
newey dinf if time >= tq(1961q3), lag(5)
pex sec14_28_dinf0_nw
forvalues p = 1/8 {
    reg dinf L(1/`p').dinf if time >= tq(1961q3), r
    pex sec14_28_dinf`p'
    icx sec14_28_dinf`p'
    newey dinf L(1/`p').dinf if time >= tq(1961q3), lag(5)
    pex sec14_28_dinf`p'_nw
}

reg dinf unrate, r
pex sec14_37_static
newey dinf unrate, lag(5)
pex sec14_37_static_nw
reg dinf L(1/4).unrate, r
pex sec14_37_dl
newey dinf L(1/4).unrate, lag(5)
pex sec14_37_dl_nw
nlcom _b[L.unrate] + _b[L2.unrate] + _b[L3.unrate] + _b[L4.unrate]
pnl sec14_37_dl_sum

reg dinf L(1/4).unrate L(1/4).dinf, r
pex sec14_39_adl
testparm L(1/4).unrate
psc sec14_39_adl_F r(F)
nlcom (_b[L.unrate]+_b[L2.unrate]+_b[L3.unrate]+_b[L4.unrate])/(1-_b[L.dinf]-_b[L2.dinf]-_b[L3.dinf]-_b[L4.dinf])
pnl sec14_39_adl_lr
newey dinf L(1/4).unrate L(1/4).dinf, lag(5)
pex sec14_39_adl_nw
testparm L(1/4).unrate
psc sec14_39_adl_nw_F r(F)
nlcom (_b[L.unrate]+_b[L2.unrate]+_b[L3.unrate]+_b[L4.unrate])/(1-_b[L.dinf]-_b[L2.dinf]-_b[L3.dinf]-_b[L4.dinf])
pnl sec14_39_adl_nw_lr

gen return = 100*(sp500/L.sp500 - 1)
reg gdp L(1/2).gdp L(1/2).return if time >= tq(1980q1), r
pex sec14_44_granger
testparm L(1/2).return
psc sec14_44_granger_F r(F)

parity_close
