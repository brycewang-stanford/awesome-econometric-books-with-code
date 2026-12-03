* Kleiber and Zeileis, Chapter 4 -- diagnostics and alternative methods of regression (ch04.do).
clear all
do kz_setup.do
parity_open ch04

* 4.1 Regression diagnostics -------------------------------------------
kzload PublicSchools
drop if missing(Expenditure)
replace Income = Income/10000
regress Expenditure Income
pex sec4_1_ps_lm
predict double hat, leverage
predict double cook, cooksd
predict double dfit, dfits
predict double covr, covratio
predict double dfb_inc, dfbeta(Income)
* dfbetas of the constant: as dfbeta(), from the fit without each observation
gen double dfb_cons = .
local n = _N
forvalues i = 1/`n' {
    quietly regress Expenditure Income if _n != `i'
    local bi = _b[_cons]
    local si = e(rmse)
    quietly regress Expenditure Income
    matrix XtXi = e(V)/e(rmse)^2
    quietly replace dfb_cons = (_b[_cons] - `bi')/(`si'*sqrt(XtXi[2,2])) in `i'
}
quietly regress Expenditure Income
foreach m in hat cook dfit covr dfb_inc {
    local id = cond("`m'" == "hat", "sec4_1_hat", cond("`m'" == "cook", "sec4_1_cooksd", ///
        cond("`m'" == "dfit", "sec4_1_dffit", cond("`m'" == "covr", "sec4_1_covratio", "sec4_1_dfbeta"))))
    forvalues i = 1/`n' {
        local s = rownames[`i']
        local s = subinstr("`s'", " ", "_", .)
        file write pfile "`id',`s'," %21.0g (`m'[`i']) ",0" _n
    }
}
local k = 2
gen inf = abs(dfb_cons) > 1 | abs(dfb_inc) > 1 | abs(dfit) > 3*sqrt(`k'/(`n'-`k')) ///
    | abs(1 - covr) > 3*`k'/(`n'-`k') | F(`k', `n'-`k', cook) > 0.5 | hat > 3*`k'/`n'
list rownames if inf
regress Expenditure Income if !inf
pex sec4_1_ps_noinf

* 4.3 (school data) quadratic, F test and HC4 Wald test
gen Income2 = Income^2
regress Expenditure Income Income2
pex sec4_3_ps_lm2
test Income2
psc sec4_3_anova r(F)
* HC4: omega_i = e_i^2/(1-h_i)^delta_i, delta_i = min(4, n h_i/k)
predict double e2, residuals
predict double h2, leverage
local k2 = e(df_m) + 1
gen om = e2^2/(1 - h2)^min(4, `n'*h2/`k2')
gen one = 1
mata: X = st_data(., ("Income", "Income2", "one")); om = st_data(., "om")
mata: XtXi = invsym(cross(X, X)); V = XtXi*cross(X, om, X)*XtXi; st_matrix("Vhc4", V)
matrix b = e(b)
local se1 = sqrt(Vhc4[1,1])
local se2 = sqrt(Vhc4[2,2])
local se3 = sqrt(Vhc4[3,3])
file write pfile "sec4_3_ps_lm2_hc4,Income," %21.0g (_b[Income]) "," %21.0g (`se1') _n
file write pfile "sec4_3_ps_lm2_hc4,Income2," %21.0g (_b[Income2]) "," %21.0g (`se2') _n
file write pfile "sec4_3_ps_lm2_hc4,_cons," %21.0g (_b[_cons]) "," %21.0g (`se3') _n
file write pfile "sec4_3_ps_lm2_hc4,_N," %21.0g (e(N)) "," _n
psc sec4_3_wald_hc4 _b[Income2]^2/Vhc4[2,2]

* 4.2 Diagnostic tests (journals) ----------------------------------------
kzload Journals
gen obs = _n
gen citeprice = price/citations
gen age = 2000 - foundingyear
gen lsubs = log(subs)
gen lciteprice = log(citeprice)
gen lciteprice2 = lciteprice^2
regress lsubs lciteprice
estat hettest lciteprice, iid
psc sec4_2_bp r(chi2)
estat hettest lciteprice lciteprice2, iid
psc sec4_2_bp2 r(chi2)
* RESET with the square and cube of the fitted values
predict double yhat, xb
gen yhat2 = yhat^2
gen yhat3 = yhat^3
quietly regress lsubs lciteprice yhat2 yhat3
test yhat2 yhat3
psc sec4_2_reset r(F)
* Goldfeld-Quandt, ordered by citeprice, split in half
sort citeprice obs
local h = floor(_N/2)
quietly regress lsubs lciteprice in 1/`h'
local m1 = e(rss)/e(df_r)
quietly regress lsubs lciteprice in `= `h' + 1'/l
psc sec4_2_gq (e(rss)/e(df_r))/`m1'
* Rainbow, ordered by age: the middle half
sort age obs
quietly regress lsubs lciteprice
local rssf = e(rss)
local nn = e(N)
local n1 = floor(0.5*`nn')
local from = ceil(1 + 0.25*(`nn' - 1))
quietly regress lsubs lciteprice in `from'/`= `from' + `n1' - 1'
psc sec4_2_rain ((`rssf' - e(rss))/(`nn' - `n1'))/(e(rss)/(`n1' - 2))
* Harvey-Collier, ordered by age: recursive residuals
gen one = 1
mata:
X = st_data(., ("one", "lciteprice")); y = st_data(., "lsubs"); n = rows(X); w = J(n - 2, 1, .)
for (r = 3; r <= n; r++) {
    Xr = X[1..r-1, .]; XtXi = invsym(cross(Xr, Xr)); b = XtXi*cross(Xr, y[1..r-1])
    w[r - 2] = (y[r] - X[r, .]*b)/sqrt(1 + X[r, .]*XtXi*X[r, .]')
}
st_numscalar("hc", abs(sqrt(n - 2)*mean(w)/sqrt(variance(w))))
end
psc sec4_2_harvey scalar(hc)

* 4.3 Robust standard errors (journals) ----------------------------------
regress lsubs lciteprice, vce(robust)
pex sec4_3_hc1
regress lsubs lciteprice, vce(hc2)
pex sec4_3_hc2
regress lsubs lciteprice, vce(hc3)
pex sec4_3_hc3
quietly regress lsubs lciteprice
predict double e, residuals
predict double h, leverage
gen om0 = e^2
gen om4 = e^2/(1 - h)^min(4, _N*h/2)
mata: X = st_data(., ("lciteprice", "one")); XtXi = invsym(cross(X, X))
foreach t in 0 4 {
    mata: V = XtXi*cross(X, st_data(., "om`t'"), X)*XtXi; st_matrix("V", V)
    file write pfile "sec4_3_hc`t',lciteprice," %21.0g (_b[lciteprice]) "," %21.0g (sqrt(V[1,1])) _n
    file write pfile "sec4_3_hc`t',_cons," %21.0g (_b[_cons]) "," %21.0g (sqrt(V[2,2])) _n
    file write pfile "sec4_3_hc`t',_N," %21.0g (e(N)) "," _n
}

* autocorrelation tests (consumption function) ---------------------------
kzload USMacroG
gen t = yq(year, period)
tsset t, quarterly
regress consumption dpi L.dpi
estat dwatson
psc sec4_2_dw r(dw)
estat bgodfrey, lags(1)
matrix C = r(chi2)
psc sec4_2_bg C[1,1]
predict double u if e(sample), residuals
wntestq u, lags(1)
psc sec4_2_ljungbox r(stat)
newey consumption dpi L.dpi, lag(4)
pex sec4_3_newey

* 4.4 Resistant regression: the OLS fit ----------------------------------
kzload OECDGrowth
gen lgrowth = log(gdp85/gdp60)
gen lgdp60 = log(gdp60)
gen linvest = log(invest)
gen lpop = log(popgrowth + .05)
regress lgrowth lgdp60 linvest lpop
pex sec4_4_solow

* 4.5 Quantile regression ------------------------------------------------
kzload CPS1988
gen lwage = log(wage)
gen exper2 = experience^2
qreg lwage experience exper2 education
pex sec4_5_lad
qreg lwage experience exper2 education, quantile(0.25)
pex sec4_5_rq25
qreg lwage experience exper2 education, quantile(0.75)
pex sec4_5_rq75
forvalues q = 5(5)95 {
    quietly qreg lwage experience exper2 education, quantile(`=`q'/100')
    foreach v in experience exper2 education _cons {
        local nm = cond("`v'" == "_cons", "Intercept", "`v'")
        file write pfile "sec4_5_rqbig,`nm'_q`q'," %21.0g (_b[`v']) ",0" _n
    }
}
parity_close
