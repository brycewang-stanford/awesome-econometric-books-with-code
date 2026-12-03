*! ppred -- OLS point forecasts and t-based 80%/95% prediction intervals
*! (predict, stdf) for observations from() .. from()+h()-1, after regress.
*! Written as f1..fh, l80_.., u80_.., l95_.., u95_.. ; exp exponentiates
*! the forecast and the bounds (a log model's median forecast).
program define ppred
    version 18
    syntax anything(name=id) , From(integer) H(integer) [EXP]
    tempvar f s
    quietly predict double `f', xb
    quietly predict double `s', stdf
    local df = e(df_r)
    local last = `from' + `h' - 1
    local k = 0
    foreach part in f l80_ u80_ l95_ u95_ {
        forvalues i = `from'/`last' {
            local j = `i' - `from' + 1
            if "`part'" == "f" local v = `f'[`i']
            if "`part'" == "l80_" local v = `f'[`i'] - invttail(`df', .1) * `s'[`i']
            if "`part'" == "u80_" local v = `f'[`i'] + invttail(`df', .1) * `s'[`i']
            if "`part'" == "l95_" local v = `f'[`i'] - invttail(`df', .025) * `s'[`i']
            if "`part'" == "u95_" local v = `f'[`i'] + invttail(`df', .025) * `s'[`i']
            if "`exp'" != "" local v = exp(`v')
            pnum `id' `part'`j' `v'
        }
    }
end
