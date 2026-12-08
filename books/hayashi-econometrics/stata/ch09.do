* Hayashi, Econometrics, Chapter 9: unit-root tests on the dollar-sterling real rate (ch09.do).
clear all
do hy_setup.do
parity_open ch09

capture program drop adfsel
program define adfsel
    * adfsel <id> <aic|bic|seq> <pmax> [trend]: choose p on the common sample, then dfuller
    args id rule pmax trend
    local best = .
    local pbest = 0
    if "`rule'" == "seq" {
        forvalues p = `pmax'(-1)1 {
            quietly regress D.z L.z L(1/`p')D.z `trend' if t > `pmax' + 1
            if abs(_b[L`p'D.z]/_se[L`p'D.z]) >= 1.645 {
                local pbest = `p'
                continue, break
            }
        }
    }
    else {
        forvalues p = 0/`pmax' {
            if `p' == 0 quietly regress D.z L.z `trend' if t > `pmax' + 1
            else quietly regress D.z L.z L(1/`p')D.z `trend' if t > `pmax' + 1
            quietly estat ic
            matrix S = r(S)
            local ic = cond("`rule'" == "aic", S[1,5], S[1,6])
            if `ic' < `best' {
                local best = `ic'
                local pbest = `p'
            }
        }
    }
    local tr = cond("`trend'" != "", "trend", "")
    quietly dfuller z, lags(`pbest') `tr'
    local zt = r(Zt)
    if `pbest' == 0 quietly regress D.z L.z `trend'
    else quietly regress D.z L.z L(1/`pbest')D.z `trend'
    pnum `id' stat `zt' lags `pbest' b_zlag _b[L.z] se_zlag _se[L.z]
end

import delimited using "$csv/lothiantaylor.csv", clear asdouble
gen double z = ln(usd_gbp) + ln(wpi_uk) - ln(wpi_us)
gen t = _n
tsset t
psum sec9_6_summ z

quietly dfuller z
local zt = r(Zt)
quietly regress D.z L.z
pnum sec9_6_df stat `zt' lags 0 b_zlag _b[L.z] se_zlag _se[L.z]
psc sec9_6_df_rho e(N)*_b[L.z]

adfsel sec9_6_adf_aic aic 14
adfsel sec9_6_adf_bic bic 14
adfsel sec9_6_adf_seq seq 14
quietly regress D.z L.z L(1/14)D.z
local zeta = 0
forvalues j = 1/14 {
    local zeta = `zeta' + _b[L`j'D.z]
}
psc sec9_6_adf_rho e(N)*_b[L.z]/(1 - `zeta')
adfsel sec9_6_adf_trend bic 14 t

pperron z
pnum sec9_6_pp zt r(Zt) zrho r(Zrho) lags r(lags)
dfgls z, notrend maxlag(1)
matrix R = r(results)
matrix list R
psc sec9_6_dfgls R[1,5]

parity_close
