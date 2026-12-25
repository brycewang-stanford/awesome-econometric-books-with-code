* Brooks, Chapter 11 -- ARMA models (ch11.do)
clear all
do bf_setup.do
parity_open ch11
* the grid of ARMA(p,q): Stata's default optimiser with a tighter stopping rule
* (Newton-Raphson with the criteria of $tight stalls on the flat likelihoods of
* the larger models)
global grid ltolerance(1e-10) iterate(300) vce(opg)
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(500) vce(opg)
use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*(hp - hp[_n-1])/hp[_n-1]
drop in 1
gen m = mofd(month)
tsset m, monthly

corrgram dhp, lags(12)
matrix AC = r(AC)
matrix PAC = r(PAC)
matrix Q = r(Q)
forvalues k = 1/12 {
    pnum sec11_1_corrgram ac`k' AC[1,`k']
}
forvalues k = 1/12 {
    pnum sec11_1_corrgram pac`k' PAC[1,`k']
}
forvalues k = 1/12 {
    pnum sec11_1_corrgram q`k' Q[1,`k']
}

arima dhp, ar(1) ma(1) $tight
parima sec11_2_arma11
estat ic
matrix S = r(S)
pnum sec11_2_ic ll S[1,3] aic S[1,5] bic S[1,6]

forvalues p = 0/5 {
    forvalues q = 0/5 {
        if `p' + `q' == 0 {
            * white noise around a mean: k = 2 (mean and variance), as in sp.arima
            quietly regress dhp
            matrix ACF_0_0 = (_b[_cons], sqrt(e(rss)/e(N)))
            pnum sec11_3_ar0 aic_q0 -2*e(ll)+4
            pnum sec11_3_ar0 bic_q0 -2*e(ll)+2*ln(e(N))
            continue
        }
        local spec
        if `p' > 0 local spec `spec' ar(1/`p')
        if `q' > 0 local spec `spec' ma(1/`q')
        * the book's command is arima dhp, `spec'; from its own start it stops
        * at a lower local maximum in many of the larger models, so arimams.ado
        * also starts it from 30 random points and keeps the highest admissible
        * maximum. This is not Stata's default run.
        arimams dhp, spec(`spec') starts(30) fit($grid)
        * then from Stata's own smaller models times a common factor near the unit
        * circle (arimacf.ado): four models have a still higher maximum there
        arimacf dhp, p(`p') q(`q') fit($grid)
        * k = p + q + 2 (constant and variance). estat ic takes the rank of e(V),
        * one less when a moving-average root is on the unit circle
        local k = colsof(e(b))
        pnum sec11_3_ar`p' aic_q`q' -2*e(ll)+2*`k'
        pnum sec11_3_ar`p' bic_q`q' -2*e(ll)+`k'*ln(e(N))
    }
}
parity_close
