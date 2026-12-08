* Pfaff, Analysis of Integrated and Cointegrated Time Series with R,
* Chapter 5 (listings 5-1 to 5-5): ADF, PP, DF-GLS and KPSS tests.
* Needs: python urca_data.py (CSV copies); SSC kpss.
clear all
do pf_setup.do
parity_open ch05

capture program drop padf
program define padf
    * padf <id> <var> <trend: 1/0>: dfuller with 3 lags, its regression and the phi tests
    args id v tr
    if `tr' {
        quietly dfuller `v', trend lags(3) regress
        local tau = r(Zt)
        local n = r(N)
        quietly regress D.`v' L.`v' L(1/3)D.`v' t
        pex `id'_reg
        quietly test L.`v' t _cons
        local phi2 = r(F)
        quietly test L.`v' t
        pnum `id' tau3 `tau' phi2 `phi2' phi3 r(F) N `n'
    }
    else {
        quietly dfuller `v', lags(3) regress
        local tau = r(Zt)
        local n = r(N)
        quietly regress D.`v' L.`v' L(1/3)D.`v'
        pex `id'_reg
        quietly test L.`v' _cons
        pnum `id' tau2 `tau' phi1 r(F) N `n'
    }
end

* 5.1 ADF, UK consumption
import delimited using "$csv/Raotbl3.csv", clear asdouble
tsset obs
generate t = obs
padf ex5_1_trend lc 1
padf ex5_1_drift lc 0
generate dlc = D.lc
padf ex5_1_diff dlc 1

* 5.2 Phillips-Perron, 11 lags
pperron lc, trend lags(11)
pnum ex5_2_trend Zt r(Zt) Zrho r(Zrho) N r(N)
pperron lc, lags(11)
pnum ex5_2_const Zt r(Zt) Zrho r(Zrho) N r(N)
pperron dlc, trend lags(11)
pnum ex5_2_diff Zt r(Zt) Zrho r(Zrho) N r(N)

* 5.3 DF-GLS, log real GNP 1909-1970
import delimited using "$csv/nporg.csv", clear asdouble
tsset year
preserve
keep if !missing(gnp_r)
generate lgnp = log(gnp_r)
dfgls lgnp, maxlag(4)
matrix R = r(results)
psc ex5_3_dfgls R[1,5]
dfgls D.lgnp, maxlag(4)
matrix R = r(results)
psc ex5_3_dfgls_diff R[1,5]
restore

* 5.5 KPSS
preserve
keep if !missing(bnd)
kpss bnd, maxlag(8) notrend
psc ex5_5_bnd r(kpss8)
restore
preserve
keep if !missing(wg_n)
generate lwg = log(wg_n)
kpss lwg, maxlag(8)
psc ex5_5_wg r(kpss8)
restore

parity_close
