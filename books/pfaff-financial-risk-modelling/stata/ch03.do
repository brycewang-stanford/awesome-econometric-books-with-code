* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 3 (ch03.do).
clear all
do pf_setup.do
parity_open ch03

* Listing 3.1: Siemens daily returns (x 100), ACF and Yule-Walker PACF
import delimited using "$csv/siemens.csv", clear asdouble case(preserve)
gen double SieRet = siemens * 100
gen double SieAbs = abs(SieRet)
gen t = _n
tsset t
quietly corrgram SieRet, lags(20) yw
matrix A = r(AC)
matrix P = r(PAC)
pvec ex3_1_acf ac A
pvec ex3_1_pacf pac P
quietly corrgram SieAbs, lags(20) yw
matrix A = r(AC)
matrix P = r(PAC)
pvec ex3_1_acf_abs ac A
pvec ex3_1_pacf_abs pac P
gsort -SieAbs
psc ex3_1_top100 SieAbs[100]

* Listing 3.2: log returns x 100 of DAX, CAC, FTSE; cross-correlograms
import delimited using "$csv/EuStockMarkets.csv", clear asdouble case(preserve)
foreach v in DAX CAC FTSE {
    gen double r`v' = 100 * (ln(`v') - ln(`v'[_n-1]))
    gen double a`v' = abs(r`v')
}
drop in 1
gen t = _n
tsset t

capture program drop pccf
program define pccf
    * pccf <id> <x> <y>: R's ccf(x, y) at lags -20..20. Stata's xcorr x y
    * at lag k is R's lag -k, so Stata's lag -k is written as lag k.
    args id x y
    tempvar c
    quietly xcorr `x' `y', lags(20) generate(`c')
    forvalues j = 1/41 {
        local k = 21 - `j'
        local nm = cond(`k' < 0, "lm" + string(-`k'), "l" + string(`k'))
        file write pfile "`id',`nm'," %21.0g (`c'[`j']) ",0" _n
    }
end
pccf ex3_2_ccf_dax_cac rDAX rCAC
pccf ex3_2_ccf_dax_cac_abs aDAX aCAC
pccf ex3_2_ccf_dax_ftse rDAX rFTSE
pccf ex3_2_ccf_dax_ftse_abs aDAX aFTSE
pccf ex3_2_ccf_cac_ftse rCAC rFTSE
pccf ex3_2_ccf_cac_ftse_abs aCAC aFTSE
* check of the sign convention (lag 1 of R = corr(x[t+1], y[t]))
quietly correlate rDAX L.rCAC
display "corr(DAX_t, CAC_t-1) = " r(rho)

* rolling 250-day correlations
mata:
X = st_data(., ("rDAX", "rCAC", "rFTSE"))
n = rows(X)
pairs = (1, 2 \ 1, 3 \ 2, 3)
names = ("dax_cac", "dax_ftse", "cac_ftse")
for (p = 1; p <= 3; p++) {
    rc = J(n - 249, 1, .)
    for (i = 250; i <= n; i++) {
        rc[i - 249] = correlation(X[|i - 249, 1 \ i, 3|][., pairs[p, .]])[2, 1]
    }
    st_numscalar("r_first", rc[1]); st_numscalar("r_last", rc[rows(rc)])
    st_numscalar("r_min", min(rc)); st_numscalar("r_max", max(rc)); st_numscalar("r_n", rows(rc))
    stata("pnum ex3_2_rollcor " + names[p] + "_first r_first " + names[p] + "_last r_last " + names[p] + "_min r_min " + names[p] + "_max r_max " + names[p] + "_n r_n")
}
end

parity_close
