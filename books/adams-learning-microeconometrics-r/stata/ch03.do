* Adams, Learning Microeconometrics with R -- Chapter 3, bounds (ch03.do).
* The simulated draws are the ones ch03_bounds.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch03

* cell means and bounds as in the book: Y X Z minY maxY -> scalars
capture program drop bnds
program define bnds
    args Y X Z minY maxY
    quietly {
        summarize `X'
        scalar PX1 = r(mean)
        scalar PX0 = 1 - r(mean)
        summarize `Y' if `X' == 1
        scalar EY_X1 = r(mean)
        summarize `Y' if `X' == 0
        scalar EY_X0 = r(mean)
        foreach z in 1 0 {
            summarize `X' if `Z' == `z'
            scalar p1 = r(mean)
            scalar p0 = 1 - r(mean)
            summarize `Y' if `X' == 1 & `Z' == `z'
            scalar e1 = r(mean)
            summarize `Y' if `X' == 0 & `Z' == `z'
            scalar e0 = r(mean)
            scalar up`z' = (e1 - `minY')*p1 + (`maxY' - e0)*p0
            scalar lo`z' = (e1 - `maxY')*p1 + (`minY' - e0)*p0
        }
        scalar nat_up = (EY_X1 - `minY')*PX1 + (`maxY' - EY_X0)*PX0
        scalar nat_lo = (EY_X1 - `maxY')*PX1 + (`minY' - EY_X0)*PX0
        scalar iv_up = min(up1, up0)
        scalar iv_lo = max(lo1, lo0)
    }
end

import delimited "$adm/sim/ch03_sim.csv", asdouble clear
gen double y0 = 2 + u
gen double y1 = 2 + b + u
gen double te = y1 - y0
gen double X = r1 < 0.3
gen double Y = (1-X)*y0 + X*y1
quietly summarize te
scalar ate = r(mean)
quietly summarize Y if X == 1
scalar m1 = r(mean)
quietly summarize Y if X == 0
pnum sec3_3_ate ate ate diff m1-r(mean)

replace X = (-1 + 2*u + 4*z + u_2) > 0
replace Y = (1-X)*y0 + X*y1
quietly summarize Y if X == 1
scalar m1 = r(mean)
quietly summarize Y if X == 0
pnum sec3_6_diff diff m1-r(mean)
quietly summarize Y
scalar minY = r(min)
scalar maxY = r(max)
bnds Y X z minY maxY
pnum sec3_6_natural upper nat_up lower nat_lo
pnum sec3_6_iv upper iv_up lower iv_lo
pnum sec3_6_monotone upper (maxY-EY_X0)*PX0 lower (EY_X1-maxY)*PX1

* 3.7 more guns, less crime
use "$adm/UpdatedStateLevelData-2010.dta", clear
drop if state == ""
gen double post = rataga if year > 1990
gen double parea = area if year > 1990
collapse (sum) shalll (mean) Y=post parea, by(state)
gen double X = shalll > 0
gen double Z = parea > 53960
bnds Y X Z 0 100000
pnum sec3_7_ate diff EY_X1-EY_X0 n _N
pnum sec3_7_natural_wide upper nat_up lower nat_lo
quietly summarize Y
scalar minY = r(min)
scalar maxY = r(max)
bnds Y X Z minY maxY
pnum sec3_7_natural upper nat_up lower nat_lo
pnum sec3_7_iv upper iv_up lower iv_lo
pnum sec3_7_monotone upper (EY_X1-minY)*PX1 lower (minY-EY_X0)*PX0

parity_close
