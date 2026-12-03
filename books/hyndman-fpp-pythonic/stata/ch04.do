* FPP, the Pythonic Way -- Chapter 4, time series features (ch04.do).
* Run ch04_features.py first (it writes the series to the cache).
* ACF features from corrgram; PACF features from Yule-Walker partial
* autocorrelations (pac, yw).
clear all
do fp_setup.do
parity_open ch04

capture program drop acffeat
program define acffeat, rclass
    * acffeat <var>: first autocorrelation, sum of squares of the first ten
    syntax varname
    quietly corrgram `varlist', lags(10)
    tempname A
    matrix `A' = r(AC)
    local s = 0
    forvalues k = 1/10 {
        local s = `s' + `A'[1,`k']^2
    }
    return scalar acf1 = `A'[1,1]
    return scalar acf10 = `s'
    return scalar acf4 = `A'[1,4]
end

capture program drop pacffeat
program define pacffeat, rclass
    * pacffeat <var>: sum of squares of the first five Yule-Walker PACF values
    syntax varname
    tempvar p
    quietly pac `varlist', yw lags(5) generate(`p') nograph
    local s = 0
    forvalues k = 1/5 {
        local s = `s' + `p'[`k']^2
    }
    return scalar pacf5 = `s'
    return scalar pacf4 = `p'[4]
end

fpload ch04_tourism
tempfile all
save `all'
forvalues g = 1/10 {
    use `all', clear
    keep if g == `g'
    gen tt = _n
    tsset tt
    gen double d1 = D.y
    gen double d2 = D2.y
    acffeat y
    pnum sec4_2_acf_features g`g'_x_acf1 r(acf1) g`g'_x_acf10 r(acf10)
    local seas = r(acf4)
    acffeat d1
    pnum sec4_2_acf_features g`g'_diff1_acf1 r(acf1) g`g'_diff1_acf10 r(acf10)
    acffeat d2
    pnum sec4_2_acf_features g`g'_diff2_acf1 r(acf1) g`g'_diff2_acf10 r(acf10)
    pnum sec4_2_acf_features g`g'_seas_acf1 `seas'
    pacffeat y
    local seas = r(pacf4)
    pnum sec4_3_pacf_features g`g'_x_pacf5 r(pacf5)
    pacffeat d1
    pnum sec4_3_pacf_features g`g'_diff1x_pacf5 r(pacf5)
    pacffeat d2
    pnum sec4_3_pacf_features g`g'_diff2x_pacf5 r(pacf5) g`g'_seas_pacf `seas'
}

parity_close
