* Shumway and Stoffer (5e), Chapter 5 -- additional time domain topics (ch05.do).
clear all
do ss_setup.do
do ss_mvspec.do
parity_open ch05

capture program drop pgarch
program define pgarch
    * pgarch <id>: arch estimates as mu, ar#, alpha#, beta#, omega, nu (the t
    * degrees of freedom, exp(lndfm2) + 2, delta-method standard error), then _N
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        local est = `b'[1,`j']
        local se = sqrt(`V'[`j',`j'])
        if "`e'" == "`e(depvar)'" local t mu
        else if "`e'" == "ARMA" local t = "ar" + cond("`nm'" == "L.ar", "1", substr("`nm'", 2, strpos("`nm'", ".") - 2))
        else if "`e'" == "ARCH" & "`nm'" == "_cons" local t omega
        else if "`e'" == "ARCH" {
            local k = cond(substr("`nm'", 1, 2) == "L.", "1", substr("`nm'", 2, strpos("`nm'", ".") - 2))
            local t = cond(strpos("`nm'", "garch"), "beta", "alpha") + "`k'"
        }
        else if "`e'" == "lndfm2" {
            local t nu
            local se = exp(`est') * `se'
            local est = exp(`est') + 2
        }
        file write pfile "`id',`t'," %21.0g (`est') "," %21.0g (`se') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

capture program drop pvar
program define pvar
    * pvar <id>: var estimates as eq_L#_var, eq_trend, eq_cons, then _N
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`nm'" == "_cons" local nm cons
        else if substr("`nm'", 1, 2) == "L." local nm = "L1_" + substr("`nm'", 3, .)
        else local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* Section 5.1 -- the ACF of the log varves
ssload varve
generate double lv = log(varve)
pacf sec5_1_acf lv 100

* Examples 5.1 and 5.2 -- ARFIMA(0,d,0) and ARFIMA(0,d,1) for the log varves (exact ML)
arfima lv
pall ex5_1
pnum ex5_1_ll ll e(ll)
arfima lv, ma(1)
pall ex5_2
pnum ex5_2_ll ll e(ll)

* Example 5.3 -- the log-periodogram regression (mvspec(lv, fast=FALSE, demean=TRUE))
pspec lv, id(ex5_3) demean nofast noexport
preserve
local m = floor(_N^.8)
clear
set obs `m'
generate double lper = log(S[1,_n])
generate double z = -2*log(2*sin(_pi*_n/634))
regress lper z
pex ex5_3_gph
restore

* Example 5.4 -- Dickey-Fuller, augmented Dickey-Fuller and Phillips-Perron
dfuller lv, trend lags(0)
pnum ex5_4_df stat r(Zt)
dfuller lv, trend lags(8)
pnum ex5_4_adf stat r(Zt)
pperron lv, trend lags(6)
pnum ex5_4_pp stat r(Zt) z_rho r(Zrho)

* Example 5.5 -- AR(2)-ARCH(1) with t errors for GNP growth
ssload GNP
generate double lg = ln(GNP)
generate double g = D.lg
preserve
keep if !missing(g)
replace t = _n
tsset t
pacf ex5_5_acf g `=ceil(10+sqrt(_N))' yw
restore
arch g, ar(1/2) arch(1) distribution(t) vce(oim) tolerance(1e-12) ltolerance(1e-14) iterate(1000)
pgarch ex5_5

* Example 5.7 -- AR(1)-GARCH(1,1) with t errors for DJIA returns
ssload djia
generate double lc = ln(close)
generate double r = D.lc
generate double r2 = r^2
preserve
keep if !missing(r)
replace t = _n
tsset t
pacf ex5_7_acf r `=ceil(10+sqrt(_N))' yw
pacf ex5_7_acf2 r2 `=ceil(10+sqrt(_N))' yw
restore
arch r, ar(1) arch(1) garch(1) distribution(t) vce(oim) tolerance(1e-12) ltolerance(1e-14) iterate(1000)
pgarch ex5_7
generate double r100 = 100 * r
arch r100, ar(1) arch(1) garch(1) distribution(t) vce(oim) tolerance(1e-12) ltolerance(1e-14) iterate(1000)
pgarch ex5_7_pct

* Example 5.9 -- two regimes for the change in influenza mortality
ssload flu
generate double d = D.flu
regress d L.d L2.d L3.d L4.d if L.d < .05
pex ex5_9_low
regress d L.d L2.d L3.d L4.d if L.d >= .05 & !missing(L.d)
pex ex5_9_high
* uTAR: the threshold of L.d by least squares (10% trimming), then each regime
forvalues k = 1/4 {
    generate double L`k' = L`k'.d
}
preserve
keep if !missing(L4)
threshold d, threshvar(L1) regionvars(L1 L2 L3 L4)
matrix T = e(thresholds)
scalar thr = T[1,2]
pnum ex5_9_tar threshold thr ssr e(ssr)
regress d L1 L2 L3 L4 if L1 <= thr
pex ex5_9_tar_low
regress d L1 L2 L3 L4 if L1 > thr
pex ex5_9_tar_high
restore

* Examples 5.10 and 5.11 -- VAR(1), lag selection, VAR(2) and forecasts
ssload mort
generate double trend = t
var cmort tempr part, lags(1) exog(trend)
pvar ex5_10
varsoc cmort tempr part, maxlag(10) exog(trend)
matrix V = r(stats)
foreach c in ll aic hqic sbic {
    local col = cond("`c'" == "ll", 2, cond("`c'" == "aic", 7, cond("`c'" == "hqic", 8, 9)))
    forvalues p = 0/10 {
        file write pfile "ex5_10_varsoc,`c'`p'," %21.0g (V[`p'+1,`col']) ",0" _n
    }
}
var cmort tempr part, lags(1/2) exog(trend)
pvar ex5_11
varlmar, mlag(2)
matrix L = r(lm)
forvalues j = 1/2 {
    file write pfile "ex5_11_lm,chi2_`j'," %21.0g (L[`j',2]) ",0" _n
}
* fcast gives no standard errors with exogenous variables; they come from
* the moving-average weights: Phi_0 = I, Phi_i = A_1 Phi_(i-1) + A_2 Phi_(i-2),
* MSE(h) = sum over i < h of Phi_i Sigma Phi_i' (Sigma the ML e(Sigma))
mata:
    b = st_matrix("e(b)")
    Sig = st_matrix("e(Sigma)")
    A1 = J(3, 3, .); A2 = J(3, 3, .)
    /* e(b) per equation: L.v1 L2.v1 L.v2 L2.v2 L.v3 L2.v3 trend _cons */
    for (e = 1; e <= 3; e++) {
        for (v = 1; v <= 3; v++) {
            A1[e, v] = b[(e - 1) * 8 + (v - 1) * 2 + 1]
            A2[e, v] = b[(e - 1) * 8 + (v - 1) * 2 + 2]
        }
    }
    Phi = J(3, 3 * 24, 0)
    Phi[., 1..3] = I(3)
    Phi[., 4..6] = A1
    for (i = 2; i < 24; i++) Phi[., 3*i+1..3*i+3] = A1 * Phi[., 3*i-2..3*i] + A2 * Phi[., 3*i-5..3*i-3]
    M = J(3, 3, 0)
    SE = J(24, 3, .)
    for (h = 1; h <= 24; h++) {
        M = M + Phi[., 3*h-2..3*h] * Sig * Phi[., 3*h-2..3*h]'
        SE[h, .] = sqrt(diagonal(M))'
    }
    st_matrix("FSE", SE)
end
local n = _N
tsappend, add(24)
replace trend = t
fcast compute f_, step(24)
local j = 0
foreach v in cmort tempr part {
    local ++j
    forvalues h = 1/24 {
        file write pfile "ex5_11_fcast,`v'_h`h'," %21.0g (f_`v'[`n'+`h']) "," %21.0g (FSE[`h',`j']) _n
    }
}

parity_close
