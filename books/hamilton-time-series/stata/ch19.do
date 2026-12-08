* Hamilton, Time Series Analysis, Chapter 19 (RcompHam94 p582.R): cointegration.
clear all
do ham_setup.do
parity_open ch19

capture program drop pdodf
program define pdodf
    * pdodf <id> <var> <k>: RcompHam94's do.DF -- DF regression with a trend
    * starting at 1 and k lagged differences, DF statistics, F of (rho,delta)=(1,0)
    args id v k
    regress `v' L.`v' tt L(1/`k')D.`v'
    pex `id'
    local z
    forvalues j = 1/`k' {
        local z `z' L`j'D.`v'
    }
    phdf `id'_stat L.`v' `z'
    test (L.`v' = 1) (tt = 0)
    psc `id'_F r(F)
end

* PPP, 1973:1-1989:10
hamm ppp
keep if inrange(m, tm(1973m1), tm(1989m10))
gen double pstar = 100*ln(PC6IT/PC6IT[1])
gen double p = 100*ln(PZUNEW/PZUNEW[1])
gen double ner = -100*ln(EXRITL/EXRITL[1])
gen double rer = p - ner - pstar
gen tt = _n
foreach v in p pstar ner rer {
    pdodf ex19_582_df_`v' `v' 12
}
pperron rer, lags(12)
pnum ex19_582_pp_rer Z_rho r(Zrho) Z_t r(Zt)

* AR(13) and its impulse response (simple, not orthogonalised)
var rer, lags(1/13)
pex ex19_582_ar13
capture erase ham19.irf
irf create ar13, set(ham19, replace) step(58)
irf table irf, impulse(rer) response(rer) noci
irf describe ar13
preserve
use ham19.irf, clear
keep if irfname == "ar13" & impulse == "rer" & response == "rer"
sort step
forvalues s = 0/58 {
    local v = irf[`s'+1]
    file write pfile "ex19_582_irf,psi`s'," %21.0g (`v') ",0" _n
}
restore
capture erase ham19.irf

* cointegrating regression and PP on its residuals
regress p ner pstar
pex ex19_582_coint
predict double u, residuals
pperron u, noconstant lags(12)
pnum ex19_582_coint_pp Z_rho r(Zrho) Z_t r(Zt)

* consumption and income, 1947Q1-1989Q3
hamq coninc
keep if inrange(q, tq(1947q1), tq(1989q3))
gen double c = 100*ln(GC82)
gen double y = 100*ln(GYD82)
gen tt = _n
pdodf ex19_582_df_y y 6
pdodf ex19_582_df_c c 6
regress c y
pex ex19_582_cy
predict double u, residuals
pperron u, noconstant lags(6)
pnum ex19_582_cy_pp Z_rho r(Zrho) Z_t r(Zt)

* dynamic OLS with four leads and lags of D.y
capture program drop pdols
program define pdols
    args id tt
    regress c y `tt' F4D.y F3D.y F2D.y FD.y D.y LD.y L2D.y L3D.y L4D.y
    pex `id'
    local T = e(N)
    local s = e(rmse)
    local trho = (_b[y]-1)/_se[y]
    tempvar e
    predict double `e' if e(sample), residuals
    preserve
    keep if !missing(`e')
    gen tsamp = _n
    tsset tsamp
    regress `e' L.`e' L2.`e', noconstant
    pex `id'_ar2
    tempvar r
    predict double `r' if e(sample), residuals
    gen double r2 = `r'^2
    summarize r2, meanonly
    local s1 = r(mean)
    local l11 = sqrt(`s1')/(1 - _b[L.`e'] - _b[L2.`e'])
    restore
    pnum `id'_t T `T' s `s' t_rho `trho' sigma1_sq `s1' lambda11 `l11' t_a `trho'*`s'/`l11'
end
pdols ex19_582_dols
pdols ex19_582_dols_tt tt

parity_close
