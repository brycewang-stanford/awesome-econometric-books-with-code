* Paccagnini, Macroeconometrics, Chapter 11 -- the unrestricted MIDAS of
* empirical_example_midas_final_portable.py
clear all
do pa_setup.do
parity_open ch11

import delimited using "$pa/ffm.csv", clear asdouble
generate q = floor(t/3)
generate k = t - 3*q + 1
keep q k fedfunds
reshape wide fedfunds, i(q) j(k)
tempfile ffm
save `ffm'
import delimited using "$pa/fred3.csv", clear asdouble
keep q gdpc1
merge 1:1 q using `ffm', keep(master match) nogenerate
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
local X
forvalues lag = 0/3 {
    foreach k in 3 2 1 {
        generate double x`lag'_`k' = L`lag'.fedfunds`k'
        local X `X' x`lag'_`k'
    }
}
regress gdp_growth `X'
pex ex11_1_umidas
scalar T = e(N)
scalar K = 12
pnum ex11_1_fit r2 e(r2) r2_a e(r2_a) aic T*ln(e(rss)/T)+2*(K+1) bic T*ln(e(rss)/T)+(K+1)*ln(T)
parity_close
