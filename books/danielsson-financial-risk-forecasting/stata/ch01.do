* Daníelsson, Financial Risk Forecasting, Chapter 1 (ch01.do).
clear all
do frf_setup.do
parity_open ch01

* Listing 1.3: sample statistics and Jarque-Bera
import delimited using "$csv/index.csv", clear asdouble
gen double y = ln(index) - ln(index[_n-1])
drop in 1
gen t = _n
tsset t
quietly summarize y, detail
pnum ex1_3_stats mean r(mean) sd r(sd) min r(min) max r(max) skew r(skewness) kurt r(kurtosis)
scalar S = r(skewness)
scalar K = r(kurtosis)
psc ex1_3_jb r(N)*(S^2/6+(K-3)^2/24)

* Listing 1.5: ACF and Ljung-Box of y and y^2
gen double y2 = y^2
foreach v in y y2 {
    local id = cond("`v'"=="y", "ex1_5_acf", "ex1_5_acf2")
    quietly corrgram `v', lags(20)
    matrix A = r(AC)
    forvalues j = 1/20 {
        pnum `id' ac`j' A[1,`j']
    }
}
quietly wntestq y, lags(20)
pnum ex1_5_lb Q r(stat) p r(p)
quietly wntestq y2, lags(20)
pnum ex1_5_lb2 Q r(stat) p r(p)

* Listing 1.9: correlations of the three stocks
import delimited using "$csv/stocks.csv", clear asdouble
foreach v in a b c {
    gen double r`v' = ln(`v') - ln(`v'[_n-1])
}
drop in 1
quietly correlate ra rb rc
matrix C = r(C)
pnum ex1_9_cor AB C[2,1] AC C[3,1] BC C[3,2]

parity_close
