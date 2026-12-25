* Hansen, Econometrics, Chapter 23: nonlinear least squares -- Stata
* reference run of chapter23.do.
clear all
do hansen_setup.do
parity_open ch23

use "$h/AJR2001", clear
gen double x = exp(logmort0)
nl (risk = {b0} + {b1}*((x^{lambda}) - 1)/{lambda}), initial(b0 0 b1 1 lambda 1) r
pall sec23_6_boxcox

use "$h/PSS2017", clear
gen double y = ln(EG_total)
gen double x1 = EC_c
gen double x2 = EC_d
nl (y = {beta} + ({nu}/{rho})*ln({alpha}*(x1^{rho}) + (1-{alpha})*(x2^{rho}))), ///
    initial(beta 0 nu 1 rho .4 alpha .5) vce(cluster country)
pall sec23_7_ces

use "$h/RR2010", clear
tsset year
gen double gdp1 = L.gdp
gen double debt1 = L.debt
drop if year == 1791
* Not the default run: the sum of squares has a kink in c at every value of
* debt1, and from the book's starting values,
*   nl (...), initial(b1 .03 b2 -.07 b3 .28 b4 3.8 c 43) r
* nl stops at 3,738.2706, above the minimum. So c is first profiled: for a
* given c the model is linear, so regress it on a grid of c from 10 to 110 (step
* .1, then .0001 around the best one) and start nl at the best point.
gen double u1 = .
gen double u2 = .
scalar best = .
scalar cb = .
forvalues pass = 1/2 {
    local lo = cond(`pass' == 1, 100, round(cb*10000) - 1000)
    local hi = cond(`pass' == 1, 1100, round(cb*10000) + 1000)
    local div = cond(`pass' == 1, 10, 10000)
    forvalues i = `lo'/`hi' {
        quietly replace u1 = (debt1 - `i'/`div')*(debt1 < `i'/`div')
        quietly replace u2 = (debt1 - `i'/`div')*(debt1 > `i'/`div')
        quietly regress gdp u1 u2 gdp1
        if e(rss) < best {
            scalar best = e(rss)
            scalar cb = `i'/`div'
            matrix B = e(b)
        }
    }
}
* The minimum is at the kink next to the best grid point: c equals the debt
* ratio of one year. nl starts there and stays. Its derivative in c is the one
* from the right (forward differences).
gen double dist = abs(debt1 - cb)
sort dist
scalar cb = debt1[1]
sort year
quietly replace u1 = (debt1 - cb)*(debt1 < cb)
quietly replace u2 = (debt1 - cb)*(debt1 > cb)
quietly regress gdp u1 u2 gdp1
matrix B = e(b)
nl (gdp = {b1}*(debt1-{c})*(debt1<{c}) + {b2}*(debt1-{c})*(debt1>{c}) + {b3}*gdp1 + {b4}), ///
    initial(b1 `=B[1,1]' b2 `=B[1,2]' b3 `=B[1,3]' b4 `=B[1,4]' c `=cb') r eps(1e-10)
psc sec23_8_kink_rss e(rss)
pall sec23_8_kink

parity_close
