* Paccagnini, Macroeconometrics, Chapter 13 -- the country models and the
* weak-exogeneity tests of empirical_example_GlobalVAR.py
clear all
do pa_setup.do
parity_open ch13

matrix W = (0.00, 0.18, 0.10, 0.12, 0.14, 0.22, 0.13, 0.11 \ ///
            0.26, 0.00, 0.18, 0.10, 0.14, 0.08, 0.12, 0.12 \ ///
            0.22, 0.36, 0.00, 0.08, 0.10, 0.07, 0.08, 0.09 \ ///
            0.28, 0.14, 0.07, 0.00, 0.21, 0.08, 0.13, 0.09 \ ///
            0.20, 0.18, 0.08, 0.18, 0.00, 0.08, 0.18, 0.10 \ ///
            0.55, 0.09, 0.07, 0.07, 0.08, 0.00, 0.07, 0.07 \ ///
            0.25, 0.14, 0.08, 0.20, 0.18, 0.07, 0.00, 0.08 \ ///
            0.22, 0.20, 0.10, 0.08, 0.14, 0.08, 0.08, 0.00)
local C USA Euro_Area UK Japan China Canada Korea Brazil
import delimited using "$pa/gvar.csv", clear asdouble
bysort country (date): generate t = _n
drop date
reshape wide gdp inf rs, i(t) j(country) string
tsset t

var gdpUSA infUSA rsUSA, lags(1)
local k = 0
foreach e in gdp inf rs {
    local ++k
    local eq : word `k' of gdpUSA infUSA rsUSA
    pex ex13_1_USA_`e', eq(`eq')
}

forvalues i = 2/8 {
    local c : word `i' of `C'
    local rs = 0
    forvalues j = 1/8 {
        local rs = `rs' + W[`i', `j']
    }
    foreach x in gdp inf rs {
        quietly generate double `x's = 0
        forvalues j = 1/8 {
            if `j' != `i' {
                local c2 : word `j' of `C'
                quietly replace `x's = `x's + W[`i', `j']/`rs' * `x'`c2'
            }
        }
    }
    foreach e in gdp inf rs {
        regress `e'`c' L.gdp`c' L.inf`c' L.rs`c' gdps infs rss L.gdps L.infs L.rss
        pex ex13_1_`c'_`e'
        if "`e'" == "gdp" predict double u if e(sample), residuals
    }
    foreach x in gdp inf rs {
        quietly generate double dy = D.`x's
        quietly generate double lagy = cond(t == 3, 0, L.dy)
        quietly regress dy lagy L.u if t >= 3
        quietly test L.u
        pnum ex13_2_weakexog_`c' F_`x' r(F)
        drop dy lagy
    }
    drop gdps infs rss u
}
parity_close
