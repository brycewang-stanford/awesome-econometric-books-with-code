* Paccagnini, Macroeconometrics, Chapter 3 -- jorda_lp_figure.py
clear all
do pa_setup.do
parity_open ch03
capture erase ch03_irf.irf

import delimited using "$pa/fred3.csv", clear asdouble
drop if missing(fedfunds)
tsset q, quarterly
generate double log_gdp = 100*ln(gdpc1)
tsfilter hp output_gap = log_gdp, smooth(1600)
generate double inflation = 100*ln(gdpdef) - 100*ln(L4.gdpdef)
generate double fed_funds = fedfunds
keep if inrange(q, tq(1960q1), tq(2007q4))
local V output_gap inflation fed_funds
foreach x of local V {
    quietly summarize `x'
    pnum ex3_1_summ `x'_mean r(mean) `x'_std r(sd) `x'_min r(min) `x'_max r(max)
}

foreach p in 4 1 {
    var `V', lags(1/`p')
    local N`p' = e(N)
    pnum ex3_2_var`p'_ic aic e(aic) sbic e(sbic) ll e(ll)
    irf create var`p', set(ch03_irf) step(20)
}

* local projections; statsmodels' HAC has no N/(N-K) factor, newey does
foreach y of local V {
    forvalues h = 0/20 {
        if "`y'" == "fed_funds" & `h' == 0 continue
        local L = max(`h'+1, 4)
        quietly newey F`h'.`y' fed_funds L(1/4).(`V'), lag(`L')
        local c = sqrt((e(N)-e(df_m)-1)/e(N))
        file write pfile "ex3_4_lp_`y',h`h'," %21.0g (_b[fed_funds]) "," %21.0g (_se[fed_funds]*`c') _n
    }
}

use ch03_irf.irf, clear
keep if impulse == "fed_funds" & step >= 1
sort irfname response step
forvalues i = 1/`=_N' {
    local id = "ex3_3_" + irfname[`i'] + "_" + response[`i']
    file write pfile "`id',h`=step[`i']'," %21.0g (irf[`i']) "," %21.0g (stdirf[`i']) _n
}
foreach p in 4 1 {
    foreach r in output_gap inflation fed_funds {
        file write pfile "ex3_3_var`p'_`r',_N,`N`p''," _n
    }
}
erase ch03_irf.irf
parity_close
