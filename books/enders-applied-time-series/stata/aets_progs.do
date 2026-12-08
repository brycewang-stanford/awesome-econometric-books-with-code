* Small programs shared by the chapter do-files (run after aets_setup.do).

capture program drop plb
program define plb
    * plb <id> <var> <model df> <lags...>: Ljung-Box Q, and its p-value with lags - df
    * degrees of freedom when that is positive
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken df 0 : 0
    foreach k of local 0 {
        quietly wntestq `v', lags(`k')
        if `k' > `df' pnum `id' Q`k' r(stat) p`k' chi2tail(`k'-`df',r(stat))
        else pnum `id' Q`k' r(stat)
    }
end

capture program drop pacx
program define pacx
    * pacx <id> <var> <lags>: sample ACF and PACF from corrgram
    args id v k
    quietly corrgram `v', lags(`k')
    tempname A P
    matrix `A' = r(AC)
    matrix `P' = r(PAC)
    forvalues j = 1/`k' {
        pnum `id' ac`j' `A'[1,`j']
    }
    forvalues j = 1/`k' {
        pnum `id' pac`j' `P'[1,`j']
    }
end

capture program drop parll
program define parll
    * parll <id>: parima followed by the log likelihood (term ll)
    args id
    parima `id'
    pnum `id' ll e(ll)
end

capture program drop presq
program define presq
    * presq <id> <model df> <lags...>: Ljung-Box of the residuals of the last arima
    gettoken id 0 : 0
    tempvar e
    quietly predict double `e' if e(sample), residuals
    plb `id' `e' `0'
end

capture program drop ptest
program define ptest
    * ptest <id>: F (or chi2) and p of the last test
    args id
    if "`r(F)'" != "" pnum `id' F r(F) p r(p)
    else pnum `id' F r(chi2) p r(p)
end

capture program drop parchll
program define parchll
    * parchll <id>: parch followed by the log likelihood (term ll)
    args id
    parch `id'
    pnum `id' ll e(ll)
end

capture program drop parchlm
program define parchlm
    * parchlm <id> <residual var> <q>: ARCH LM regression of the squared residuals on q lags, F test
    args id e q
    tempvar e2
    quietly gen double `e2' = `e'^2
    quietly regress `e2' L(1/`q').`e2'
    pex `id'_reg
    quietly testparm L(1/`q').`e2'
    pnum `id' F r(F) p r(p)
end

capture program drop pdescr
program define pdescr
    * pdescr <id> <var>: summarize, detail as describe() in aetsfit.py
    args id v
    quietly summarize `v', detail
    pnum `id' N r(N) mean r(mean) sd r(sd) skew r(skewness) kurt r(kurtosis) min r(min) max r(max)
end
